//! Undo, redo, and in-place journal step editing ([`crate::history`]).

use std::sync::Arc;

use serde_json::{Value, json};

use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most steps one undo or redo takes (the undo history holds at most this many).
const MAX_COUNT: u64 = crate::history::MAX_UNDO_STEPS as u64;

/// `count` steps (default 1), each a whole number in 1..=MAX_COUNT.
fn count(p: &Value) -> Result<usize> {
    match p.get("count") {
        None | Some(Value::Null) => Ok(1),
        Some(v) => v
            .as_u64()
            .filter(|n| (1..=MAX_COUNT).contains(n))
            .map(|n| n as usize)
            .ok_or_else(|| EngineError::Params(format!("`count` must be a whole number from 1 to {MAX_COUNT}"))),
    }
}

/// Run `step` `count` times; the reply is the last one's (an error when not even one could).
fn repeat(s: &mut Session, p: &Value, step: fn(&mut Session) -> Result<Value>) -> Result<Value> {
    let n = count(p)?;
    let mut reply = step(s)?;
    for _ in 1..n {
        match step(s) {
            Ok(r) => reply = r,
            Err(_) => break,
        }
    }
    Ok(reply)
}

pub const UNDO: CommandSpec = CommandSpec {
    id: "edit.undo",
    label: "Undo",
    params: r#"{"count"?: 1} — takes back the last command that changed the model (or reverts the last `edit.journal.step` edit when at its post-edit state); `count` takes back that many, as far as the history reaches"#,
    form: Some(super::forms::COUNT),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| repeat(s, p, Session::undo),
};

pub const REDO: CommandSpec = CommandSpec {
    id: "edit.redo",
    label: "Redo",
    params: r#"{"count"?: 1} — runs the last undone command's change (or undone `edit.journal.step` edit) again; `count` redoes that many, as far as there are undone commands"#,
    form: Some(super::forms::COUNT),
    kind: CommandKind::Session,
    requires: &[],
    run: |s, p| repeat(s, p, Session::redo),
};

pub const ROLL: CommandSpec = CommandSpec {
    id: "edit.roll",
    label: "Roll History",
    params: r#"{"to": 0} — rolls the journal marker 1-to-1 to `to` steps within the reachable undo/redo range without triggering edit-level undo/redo"#,
    form: Some(super::forms::ROLL),
    kind: CommandKind::Session,
    requires: &[],
    run: roll_history,
};

/// Maximum journal step index or roll target accepted by `edit.roll` and `edit.journal.step`.
pub(crate) const MAX_JOURNAL_STEP: i64 = 1_000_000_000;

fn parse_step(p: &Value, key: &'static str) -> Result<usize> {
    let raw = p
        .get(key)
        .and_then(Value::as_u64)
        .filter(|&n| n <= MAX_JOURNAL_STEP as u64)
        .ok_or_else(|| EngineError::param(key, ProblemKind::NotAWholeNumber { min: 0, max: MAX_JOURNAL_STEP }))?;
    usize::try_from(raw).map_err(|_| EngineError::param(key, ProblemKind::NotAWholeNumber { min: 0, max: MAX_JOURNAL_STEP }))
}

fn roll_history(s: &mut Session, p: &Value) -> Result<Value> {
    let target = parse_step(p, "to")?;
    s.roll_to(target)
}

pub const JOURNAL_STEP: CommandSpec = CommandSpec {
    id: "edit.journal.step",
    label: "Edit History Step",
    params: r#"{"index": 0, "params": {...}, "discard_redo"?: false} — replaces the parameters of journal step `index` (0-based, in the session's input units: display units interactively, or the script header's units inside a script) and atomically replays downstream steps, including undone steps by default. Set `discard_redo` to true to replay only active steps and discard all undone steps on success. The unmodified replay must reproduce the selected history exactly and each edited replay step must change the model. The reply counts `discarded_redo` steps and lists replay `warnings`"#,
    form: Some(super::forms::EDIT_JOURNAL_STEP),
    kind: CommandKind::Session,
    requires: &[],
    run: edit_journal_step,
};

/// Whether a journalled command can be edited in place (`edit.journal.step` and History bar):
/// any `CommandKind::Model` command with a non-empty parameter form, excluding `file.*` and
/// `edit.*`.
pub fn is_journal_step_editable(command: &str) -> bool {
    if command.starts_with("file.") || command.starts_with("edit.") {
        return false;
    }
    crate::find_command(command).is_some_and(|spec| spec.kind == CommandKind::Model && spec.form.is_some_and(|fields| !fields.is_empty()))
}

fn edit_journal_step(s: &mut Session, p: &Value) -> Result<Value> {
    let index = parse_step(p, "index")?;
    let discard_redo = match p.get("discard_redo") {
        None | Some(Value::Null) => false,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::param("discard_redo", ProblemKind::NotABool))?,
    };
    let Some((target_id, old_params)) = s.journal.get(index).cloned() else {
        return Err(EngineError::Params(format!("journal has no step with index {index} (the journal has {} steps)", s.journal.len())));
    };
    let new_params = p.get("params").filter(|v| v.is_object()).ok_or_else(|| EngineError::param("params", ProblemKind::NotAnObject))?;
    if !is_journal_step_editable(&target_id) {
        return Err(EngineError::Params(format!("step {} (`{target_id}`) cannot be edited", index + 1)));
    }
    let target_spec = crate::find_command(&target_id).ok_or_else(|| EngineError::UnknownCommand(target_id.clone()))?;
    let target_form = target_spec.form.ok_or_else(|| EngineError::Params(format!("step {} (`{target_id}`) has no parameter form", index + 1)))?;

    // Validate `new_params` against the target command's schema in `s.input_units()` before rollback/replay.
    crate::check_keys(target_spec, new_params)?;
    let input = s.input_units().clone();
    let target_frame = match crate::units::frame(&target_id) {
        crate::units::Frame::Si => crate::units::si(),
        crate::units::Frame::Geometry => crate::units::geometry(),
        crate::units::Frame::Input => &input,
    };
    if let Err(err) = crate::units::convert_params(target_form, new_params, &input, target_frame) {
        return Err(match err {
            EngineError::Param(prob) => EngineError::Param(crate::schema::refine(target_form, new_params, prob)),
            other => other,
        });
    }

    // Annotate bare numbers in `s.input_units()` when the journal header's unit system differs so
    // `run_script_kept` (which pins `journal_header.units`) interprets them accurately.
    let prepared_params =
        if input != *s.journal_reads(&target_id) { crate::units::with_units(target_form, new_params, &input) } else { new_params.clone() };

    let (undo_len, redo_len) = s.undo_depth();
    let oldest_undo = s.journal.len().saturating_sub(undo_len);
    let from_start = index < oldest_undo;
    let replay_start = if from_start { 0 } else { index };
    if from_start && s.non_journalled_base {
        return Err(EngineError::Params("steps beyond undo history cannot be edited on a model imported from a solver deck".into()));
    }
    verify_replay_baseline(s, from_start, index, oldest_undo, discard_redo)?;
    let mut full_journal = s.journal.clone();
    let verified_sources = if discard_redo {
        &s.sources
    } else {
        full_journal.extend(s.redo_entries().cloned());
        s.final_sources()
    };

    let is_last_step_no_redo = !from_start && index + 1 == s.journal.len() && redo_len == 0;
    let work_undo_budget = (!is_last_step_no_redo).then(|| s.undo_limit().saturating_sub(s.history_bytes())).filter(|&b| b > 0);
    let mut work = if from_start {
        prepare_from_start_session(s, work_undo_budget)?
    } else {
        let pre_state = s.undo_state_at(index - oldest_undo).ok_or_else(|| EngineError::Params("step is no longer in undo history".into()))?;
        prepare_within_history_replay(s, index, pre_state, work_undo_budget)
    };

    let mut commands = full_journal.iter().enumerate().skip(replay_start).map(|(k, (cmd, params))| {
        let step_params = if k == index { &prepared_params } else { params };
        json!({"command": cmd, "params": step_params})
    });
    let active_len = s.journal.len() - replay_start;
    let header = replay_script(&s.journal_header, commands.by_ref().take(active_len).collect())?;
    let run = work.run_script_kept(&header, |_| ())?;
    if let Some(failure) = run.failure {
        if failure.error.is_cancelled() {
            return Err(failure.error);
        }
        let failing_index = replay_start + failure.index;
        if failing_index == index {
            return Err(failure.error);
        }
        let cmd_label = failure.command.as_deref().unwrap_or("unknown");
        let label = if failing_index > index {
            format!("downstream step {} ({cmd_label})", failing_index + 1)
        } else {
            format!("step {} ({cmd_label})", failing_index + 1)
        };
        return Err(EngineError::context(label, failure.error));
    }

    // A step that no longer changes the model (a move onto the node's own place) is not
    // journalled; committing would drop it from History under the edited step's index.
    if work.journal.len() != s.journal.len() {
        return Err(EngineError::Params(
            "cannot edit step: the edit would leave a command that no longer changes the model, which History would drop".into(),
        ));
    }
    let mut warnings = replay_warnings(&run.results, replay_start);
    if !discard_redo && redo_len > 0 {
        let header = replay_script(&s.journal_header, commands.collect())?;
        let run = work.run_script_kept(&header, |_| ())?;
        if let Some(failure) = run.failure {
            if failure.error.is_cancelled() {
                return Err(failure.error);
            }
            let cmd = failure.command.as_deref().unwrap_or("unknown");
            let step = s.journal.len() + failure.index + 1;
            return Err(EngineError::context(
                format!("redo step {step} ({cmd}) conflicts with this edit. Discard undone steps to retry (discard_redo = true)"),
                failure.error,
            ));
        }
        if work.journal.len() != full_journal.len() {
            return Err(EngineError::Params("A redo step no longer changes the model. Discard undone steps to retry (discard_redo = true)".into()));
        }
        warnings.extend(replay_warnings(&run.results, s.journal.len()));
    }
    verify_committed_sources(&full_journal, index, &target_id, &old_params, &prepared_params, verified_sources, &work.sources)?;

    work.non_journalled_base = if from_start { false } else { s.non_journalled_base };
    work.opened = s.opened;
    work.view = s.view.clone();
    super::view::forget_missing(&mut work);
    work.path = s.path.clone();
    work.migrated_from = s.migrated_from;
    work.migration_notes = s.migration_notes.clone();
    work.sample = s.sample;
    work.saved_revision = s.saved_revision;
    work.crash_journal = s.crash_journal;
    work.origin = s.origin;
    if work.revision == s.revision {
        work.revision = crate::next_revision();
    }
    work.refresh_results();
    fieldcraft_model::progress::check()?;
    let replayed = work.journal.len().saturating_sub(replay_start);
    work.commit_edit_history(s, from_start, index, oldest_undo, replayed);
    let undo_after = work.undo_depth();
    *s = work;

    Ok(json!({
        "index": index,
        "command": target_id,
        "replayed": replayed,
        "from_start": from_start,
        "undo": undo_after.0,
        "redo": undo_after.1,
        "discarded_redo": if discard_redo { redo_len } else { 0 },
        "warnings": warnings,
    }))
}

/// The `warnings` each replayed step replied with, prefixed by its journal step number (a packed
/// source opened in place of a missing file is reported this way).
fn replay_warnings(results: &[Value], replay_start: usize) -> Vec<String> {
    results
        .iter()
        .enumerate()
        .flat_map(|(k, reply)| {
            reply
                .get("warnings")
                .and_then(Value::as_array)
                .into_iter()
                .flatten()
                .filter_map(Value::as_str)
                .map(move |w| format!("step {}: {w}", replay_start + k + 1))
        })
        .collect()
}

fn prepare_replay_session(s: &Session, undo_budget: Option<usize>) -> Session {
    let mut work = Session {
        default_units: s.default_units.clone(),
        path: s.path.clone(),
        migrated_from: s.migrated_from,
        migration_notes: s.migration_notes.clone(),
        sample: s.sample,
        saved_revision: s.saved_revision,
        results: s.results.clone(),
        result_inputs: s.result_inputs.clone(),
        results_stored: s.results_stored,
        saved_results: s.saved_results,
        kept_results: s.kept_results,
        external: s.external.clone(),
        external_generation: s.external_generation,
        saved_external_generation: s.saved_external_generation,
        external_range: s.external_range.clone(),
        fatigue_fields: s.fatigue_fields.clone(),
        external_view: s.external_view.clone(),
        saved_external_view: s.saved_external_view.clone(),
        results_view: s.results_view.clone(),
        section: s.section,
        style: s.style,
        limits: s.limits,
        file_access: s.file_access.clone(),
        opened: s.opened,
        saved_view: s.saved_view.clone(),
        embedded: s.embedded.clone(),
        embedded_design_paths: s.embedded_design_paths.clone(),
        embedded_mesh_paths: s.embedded_mesh_paths.clone(),
        run: s.run.clone(),
        saved_run: s.saved_run.clone(),
        pack_geometry: s.pack_geometry,
        pending_view: s.pending_view.clone(),
        camera: s.camera.clone(),
        camera_requests: s.camera_requests,
        solver_diagnostics: s.solver_diagnostics.clone(),
        solver_diagnostic: s.solver_diagnostic.clone(),
        spacemouse: s.spacemouse,
        ..Session::default()
    };
    match undo_budget {
        Some(budget) if budget > 0 => {
            work.set_record_undo(true);
            work.set_undo_memory(budget);
        }
        _ => work.set_record_undo(false),
    }
    let full_journal: Vec<(String, Value)> = s.journal.iter().cloned().chain(s.redo_entries().cloned()).collect();
    work.populate_embedded_paths(s.final_sources(), &full_journal);
    work
}

pub(crate) fn prepare_from_start_session(s: &Session, undo_budget: Option<usize>) -> Result<Session> {
    let mut work = prepare_replay_session(s, undo_budget);
    if let Some(label) = s.sample
        && s.sources.design.is_none()
        && s.design.is_some()
        && !s.journal.iter().any(|(c, _)| c == "geometry.open")
        && let Some(sample) = crate::sample::SAMPLES.iter().find(|x| x.label == label)
        && let Some(design) = sample.open_design()?
    {
        work.design = Some(Arc::new(design));
    }
    Ok(work)
}

pub(crate) fn prepare_within_history_replay(s: &Session, index: usize, pre_state: crate::history::State, undo_budget: Option<usize>) -> Session {
    let mut replay = prepare_replay_session(s, undo_budget);
    replay.restore(pre_state);
    replay.journal = s.journal.get(..index).unwrap_or_default().to_vec();
    replay.journal_header = s.journal_header.clone();
    replay
}

fn replay_script_value<'a>(header: &fieldcraft_io::JournalHeader, entries: impl IntoIterator<Item = &'a (String, Value)>) -> Result<Value> {
    let commands: Vec<Value> = entries.into_iter().map(|(cmd, params)| json!({"command": cmd, "params": params})).collect();
    replay_script(header, commands)
}

fn replay_script(header: &fieldcraft_io::JournalHeader, commands: Vec<Value>) -> Result<Value> {
    let mut obj = serde_json::to_value(header).map_err(|e| EngineError::Params(format!("cannot serialize journal header: {e}")))?;
    if let Some(map) = obj.as_object_mut() {
        map.insert("commands".into(), Value::Array(commands));
    }
    Ok(obj)
}

fn verify_replay_baseline(s: &Session, from_start: bool, index: usize, oldest_undo: usize, discard_redo: bool) -> Result<()> {
    let prefix_msg = if from_start { "cannot edit steps beyond undo history" } else { "cannot edit step" };
    let (mut base, replay_start) = if from_start {
        (prepare_from_start_session(s, None)?, 0)
    } else {
        let pre_state = s.undo_state_at(index - oldest_undo).ok_or_else(|| EngineError::Params("step is no longer in undo history".into()))?;
        (prepare_within_history_replay(s, index, pre_state, None), index)
    };
    let header = replay_script_value(&s.journal_header, s.journal.get(replay_start..).unwrap_or_default())?;
    let run = base.run_script_kept(&header, |_| ())?;
    if let Some(failure) = run.failure {
        if failure.error.is_cancelled() {
            return Err(failure.error);
        }
        let cmd = failure.command.as_deref().unwrap_or("unknown");
        return Err(EngineError::Params(format!(
            "{prefix_msg}: replaying the existing journal failed at step {} ({cmd}): {}",
            replay_start + failure.index + 1,
            failure.error
        )));
    }
    fieldcraft_model::progress::check()?;
    if let Some(what) = session_replay_mismatch(s, &base)? {
        return Err(EngineError::Params(format!("{prefix_msg}: replaying the existing journal does not reproduce the current {what}")));
    }
    if !discard_redo && let Some(final_state) = s.final_redo_state() {
        let redo_header = replay_script_value(&s.journal_header, s.redo_entries())?;
        let redo_run = base.run_script_kept(&redo_header, |_| ())?;
        if let Some(failure) = redo_run.failure {
            if failure.error.is_cancelled() {
                return Err(failure.error);
            }
            let cmd = failure.command.as_deref().unwrap_or("unknown");
            return Err(EngineError::Params(format!(
                "{prefix_msg}: replaying the existing journal failed at redo step {} ({cmd}): {}",
                s.journal.len() + failure.index + 1,
                failure.error
            )));
        }
        fieldcraft_model::progress::check()?;
        if let Some(what) = state_replay_mismatch(final_state, &base)? {
            return Err(EngineError::Params(format!("{prefix_msg}: replaying the redo branch does not reproduce the current {what}")));
        }
    }
    Ok(())
}

fn active_mesh_import_steps(journal: &[(String, Value)], edited: Option<(usize, &Value)>) -> Vec<usize> {
    let is_new_open = |idx: usize, cmd: &str, params: &Value| {
        let p = edited.and_then(|(ei, ep)| (ei == idx).then_some(ep)).unwrap_or(params);
        cmd == "geometry.open" && p.get("model").and_then(Value::as_str) == Some("new")
    };
    let reset_at = journal.iter().enumerate().rposition(|(idx, (cmd, params))| is_new_open(idx, cmd, params)).map_or(0, |idx| idx + 1);
    journal.iter().enumerate().skip(reset_at).filter(|(_, (cmd, _))| cmd == "geometry.import.mesh").map(|(idx, _)| idx).collect()
}

fn verify_committed_sources(
    full_journal: &[(String, Value)],
    index: usize,
    target_id: &str,
    old_params: &Value,
    new_params: &Value,
    verified: &fieldcraft_io::Geometry,
    committed: &fieldcraft_io::Geometry,
) -> Result<()> {
    let same_path = old_params.get("path") == new_params.get("path");
    let replaces_final_design =
        target_id == "geometry.open" && !same_path && full_journal.iter().rposition(|(c, _)| c == "geometry.open") == Some(index);
    if !replaces_final_design
        && committed.design.as_ref().map(fieldcraft_io::SourceFile::sha256) != verified.design.as_ref().map(fieldcraft_io::SourceFile::sha256)
    {
        return Err(EngineError::Params("cannot edit step: design file changed during replay".into()));
    }
    let orig_imports = active_mesh_import_steps(full_journal, None);
    let new_imports = active_mesh_import_steps(full_journal, Some((index, new_params)));
    if let (Some(v_off), Some(c_off)) = (verified.meshes.len().checked_sub(orig_imports.len()), committed.meshes.len().checked_sub(new_imports.len()))
    {
        for (new_slot, &step_idx) in new_imports.iter().enumerate() {
            if step_idx == index && target_id == "geometry.import.mesh" && !same_path {
                continue;
            }
            if let Some(orig_slot) = orig_imports.iter().position(|&k| k == step_idx)
                && committed.meshes.get(c_off + new_slot).map(fieldcraft_io::SourceFile::sha256)
                    != verified.meshes.get(v_off + orig_slot).map(fieldcraft_io::SourceFile::sha256)
            {
                return Err(EngineError::Params("cannot edit step: imported mesh file changed during replay".into()));
            }
        }
    } else if !committed.meshes.iter().map(fieldcraft_io::SourceFile::sha256).eq(verified.meshes.iter().map(fieldcraft_io::SourceFile::sha256)) {
        return Err(EngineError::Params("cannot edit step: imported mesh file changed during replay".into()));
    }
    Ok(())
}

fn snapshot_mismatch(
    model: &fieldcraft_model::Model,
    sources: &fieldcraft_io::Geometry,
    surfaces: &[Arc<fieldcraft_geometry::tagged_mesh::TaggedSurface>],
    design: &Option<Arc<fieldcraft_geometry::Design>>,
    replayed: &Session,
) -> Result<Option<&'static str>> {
    if *model != replayed.model {
        return Ok(Some("model"));
    }
    if *sources != replayed.sources {
        return Ok(Some("geometry sources"));
    }
    if !same_surfaces(surfaces, &replayed.surfaces) {
        return Ok(Some("imported surfaces"));
    }
    if !same_design(design, &replayed.design)? {
        return Ok(Some("design"));
    }
    Ok(None)
}

fn session_replay_mismatch(original: &Session, replayed: &Session) -> Result<Option<&'static str>> {
    snapshot_mismatch(&original.model, &original.sources, &original.surfaces, &original.design, replayed)
}

fn state_replay_mismatch(original: &crate::history::State, replayed: &Session) -> Result<Option<&'static str>> {
    snapshot_mismatch(original.model(), original.sources(), original.surfaces(), original.design(), replayed)
}

fn same_surfaces(a: &[Arc<fieldcraft_geometry::tagged_mesh::TaggedSurface>], b: &[Arc<fieldcraft_geometry::tagged_mesh::TaggedSurface>]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.as_ref() == y.as_ref())
}

fn same_design(a: &Option<Arc<fieldcraft_geometry::Design>>, b: &Option<Arc<fieldcraft_geometry::Design>>) -> Result<bool> {
    match (a.as_deref(), b.as_deref()) {
        (None, None) => Ok(true),
        (Some(a), Some(b)) => {
            if a.name != b.name
                || a.errors != b.errors
                || a.cuts != b.cuts
                || a.defeat_report() != b.defeat_report()
                || a.midsurfaces() != b.midsurfaces()
            {
                return Ok(false);
            }
            if !same_shapes(&a.bodies, &b.bodies)? {
                return Ok(false);
            }
            if !a.defeat_report().is_empty() && !same_shapes(&a.undefeatured().bodies, &b.undefeatured().bodies)? {
                return Ok(false);
            }
            Ok(a.features(None)? == b.features(None)?)
        }
        _ => Ok(false),
    }
}

fn same_shapes(a: &[fieldcraft_geometry::Shape], b: &[fieldcraft_geometry::Shape]) -> Result<bool> {
    if a.len() != b.len() {
        return Ok(false);
    }
    for (sa, sb) in a.iter().zip(b) {
        fieldcraft_model::progress::check()?;
        if sa.name != sb.name
            || sa.color != sb.color
            || sa.faces() != sb.faces()
            || sa.has_merged_faces() != sb.has_merged_faces()
            || sa.shells()? != sb.shells()?
            || sa.measure()? != sb.measure()?
            || sa.face_surfaces()? != sb.face_surfaces()?
            || sa.projection_surfaces()? != sb.projection_surfaces()?
            || sa.edges()? != sb.edges()?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use crate::Session;

    #[test]
    fn undo_and_redo_take_a_count_and_stop_at_the_ends() {
        let mut s = Session::default();
        for l in 1..=4 {
            s.execute("mesh.node.add", &json!({"label": l, "xyz": [l, 0, 0]})).unwrap();
        }
        s.execute("edit.undo", &json!({"count": 3})).unwrap();
        assert_eq!(s.journal.len(), 1);
        s.execute("edit.redo", &json!({"count": 100})).unwrap();
        assert_eq!(s.journal.len(), 4, "as far as there are undone commands");
        for bad in [json!({"count": 0}), json!({"count": -1}), json!({"count": 1e9}), json!({"count": "x"}), json!({"count": 2.5})] {
            assert!(s.execute("edit.undo", &bad).is_err(), "{bad}");
        }
        assert_eq!(s.journal.len(), 4);
    }

    #[test]
    fn edit_journal_step_live_history_preserves_undo_redo_and_roll() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));

        let reply = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.29}}}),
            )
            .unwrap();
        assert_eq!(reply["index"], 0);
        assert_eq!(reply["command"], "model.material.create");
        assert_eq!(reply["from_start"], false);
        assert_eq!(reply["replayed"], 3);
        assert_eq!(s.journal.len(), 3);
        assert_eq!(s.undo_depth(), (3, 0));
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3, "210 GPa in SI: {young}");
        assert!(s.model.node(1).is_some() && s.model.node(2).is_some());

        // Timeline rolling (`edit.roll`) walks 1-to-1 cleanly, and `edit.undo`/`edit.redo`
        // reverts and re-applies the edit.
        s.execute("edit.roll", &json!({"to": 1})).unwrap();
        assert_eq!(s.journal.len(), 1);
        assert_eq!(s.undo_depth(), (1, 2));
        s.execute("edit.roll", &json!({"to": 3})).unwrap();
        assert_eq!(s.journal.len(), 3);
        assert_eq!(s.undo_depth(), (3, 0));

        let undo_edit = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(undo_edit["undone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 200_000e6).abs() < 1e-3);
        let redo_edit = s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(redo_edit["redone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);
    }

    #[test]
    fn edit_journal_step_beyond_history_replays_from_step_0_and_preserves_metadata() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "RP1", "xyz": [10, 20, 30]})).unwrap();
        let dir = crate::tests::TempDir::new();
        let file_path = dir.path().join("model.fieldcraft");
        s.execute("file.save_as", &json!({"path": file_path.to_str().unwrap()})).unwrap();

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": file_path.to_str().unwrap()})).unwrap();
        assert_eq!(reopened.undo_depth(), (0, 0));
        let opened_id = reopened.opened();
        let saved_path = reopened.path.clone();

        let reply = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Al", "elastic": {"type": "isotropic", "young": 72_000, "poisson": 0.33}}}),
            )
            .unwrap();
        assert_eq!(reply["from_start"], true);
        assert_eq!(reply["replayed"], 2);
        assert_eq!(reopened.opened(), opened_id);
        assert_eq!(reopened.path, saved_path);
        assert_eq!(reopened.undo_depth(), (2, 0));
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = reopened.model.material("Al").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Al");
        };
        assert!((young - 72_000e6).abs() < 1e-3);
        assert!(reopened.model.reference_point("RP1").is_some());

        // Also test BEYOND_HISTORY on a sample with a design (`ibeam`).
        let mut sample_s = Session::default();
        sample_s.execute("file.sample", &json!({"name": "ibeam"})).unwrap();
        let mat_idx = sample_s.journal.iter().position(|(c, _)| c == "model.material.create").unwrap();
        let mat_params = sample_s.journal_params_shown("model.material.create", &sample_s.journal[mat_idx].1);
        let mut updated = mat_params.clone();
        updated["elastic"]["young"] = json!(205_000);
        let res = sample_s.execute("edit.journal.step", &json!({"index": mat_idx, "params": updated})).unwrap();
        assert_eq!(res["from_start"], true);
        assert!(sample_s.design.is_some());
    }

    #[test]
    fn edit_journal_step_packed_geometry_fallback_and_new_missing_path_refused() {
        let design_bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("part.solidcraft");
        std::fs::write(&design_path, &design_bytes).unwrap();
        let stl_path = dir.path().join("tri.stl");
        std::fs::write(
            &stl_path,
            "solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 10 0 0\nvertex 0 10 0\nendloop\nendfacet\nendsolid t\n",
        )
        .unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        s.execute("geometry.import.mesh", &json!({"path": stl_path.to_str().unwrap()})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        let model_path = dir.path().join("packed.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap(), "geometry": "embed"})).unwrap();

        // Delete original geometry files from disk.
        std::fs::remove_file(&design_path).unwrap();
        std::fs::remove_file(&stl_path).unwrap();

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        assert!(reopened.pack_geometry);
        // Editing step 2 replays from step 0 using embedded design & mesh bytes.
        let ok = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 2, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap();
        assert_eq!(ok["from_start"], true);
        let warnings: Vec<&str> = ok["warnings"].as_array().unwrap().iter().filter_map(serde_json::Value::as_str).collect();
        assert!(warnings.iter().any(|w| w.starts_with("step 1: ") && w.contains("part.solidcraft")), "{warnings:?}");
        assert!(warnings.iter().any(|w| w.starts_with("step 2: ") && w.contains("tri.stl")), "{warnings:?}");
        assert!(reopened.design.is_some());
        assert_eq!(reopened.surfaces.len(), 1);

        // Direct geometry.open / geometry.import.mesh on a reopened packed session with missing
        // original files still falls back to embedded bytes, but emits a warning naming the file.
        let warn_design = reopened.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        assert!(
            warn_design["warnings"]
                .as_array()
                .is_some_and(|w| w.iter().any(|v| v.as_str().is_some_and(|s| s.contains("embedded in the model was opened instead")))),
            "{warn_design}"
        );
        let warn_mesh = reopened.execute("geometry.import.mesh", &json!({"path": stl_path.to_str().unwrap()})).unwrap();
        assert!(
            warn_mesh["warnings"]
                .as_array()
                .is_some_and(|w| w.iter().any(|v| v.as_str().is_some_and(|s| s.contains("embedded in the model was opened instead")))),
            "{warn_mesh}"
        );

        // Editing geometry.open or geometry.import.mesh to a NEW nonexistent path must NOT fall back to embedded bytes.
        let before_rev = reopened.revision();
        let missing_design = dir.path().join("other_missing.solidcraft");
        let err_design =
            reopened.execute("edit.journal.step", &json!({"index": 0, "params": {"path": missing_design.to_str().unwrap()}})).unwrap_err();
        assert!(matches!(err_design, crate::EngineError::File(fieldcraft_io::Error::Io(_))), "{err_design}");
        assert!(err_design.to_string().contains("other_missing.solidcraft"), "{err_design}");
        assert_eq!(reopened.revision(), before_rev);

        let missing_stl = dir.path().join("other_missing.stl");
        let err_mesh = reopened.execute("edit.journal.step", &json!({"index": 1, "params": {"path": missing_stl.to_str().unwrap()}})).unwrap_err();
        assert!(matches!(err_mesh, crate::EngineError::File(fieldcraft_io::Error::Io(_))), "{err_mesh}");
        assert!(err_mesh.to_string().contains("other_missing.stl"), "{err_mesh}");
        assert_eq!(reopened.revision(), before_rev);
    }

    #[test]
    fn edit_journal_step_retains_unaffected_results_via_definition_hash() {
        let mut s = Session::default();
        crate::cmd::define::tests::defined_bar(&mut s);
        let step_name = s.model.steps().first().unwrap().name.clone();
        // Add a second load not active in `step_name`.
        s.execute("model.load.create", &json!({"name": "ExtraLoad", "type": "gravity", "acceleration": [0, 0, -9.81]})).unwrap();
        s.execute("solve.run", &json!({})).unwrap();
        assert!(s.result(&step_name).is_some());

        // Edit the unrelated "ExtraLoad" -> `step_name`'s solved result remains current.
        let extra_idx = s.journal.iter().position(|(c, p)| c == "model.load.create" && p["name"] == "ExtraLoad").unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": extra_idx, "params": {"name": "ExtraLoad", "type": "gravity", "acceleration": [0, 0, -19.62]}}),
        )
        .unwrap();
        assert!(s.result(&step_name).is_some(), "unaffected step result should remain current");

        // Edit the material used by the solved bar -> solved step result goes stale.
        let steel_idx = s.journal.iter().position(|(c, p)| c == "model.material.create" && p["name"] == "Steel").unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": steel_idx, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 250_000, "poisson": 0.3}}}),
        )
        .unwrap();
        assert!(s.result(&step_name).is_none(), "affected step result should become stale");
    }

    #[test]
    fn edit_journal_step_non_si_display_units_round_trip() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [25.4, 0, 0]})).unwrap();
        // Switch display units to inches (ips).
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let shown = s.journal_params_shown("mesh.node.add", &s.journal[0].1);
        assert!((shown["xyz"][0].as_f64().unwrap() - 1.0).abs() < 1e-9, "25.4 mm == 1 in: {shown}");

        // Edit to 2.0 inches via edit.journal.step.
        s.execute("edit.journal.step", &json!({"index": 0, "params": {"label": 1, "xyz": [2.0, 0, 0]}})).unwrap();
        let x_m = s.model.node(1).unwrap().xyz[0];
        assert!((x_m - 0.0508).abs() < 1e-12, "2 in == 0.0508 m: {x_m}");
        let shown_after = s.journal_params_shown("mesh.node.add", &s.journal[0].1);
        assert!((shown_after["xyz"][0].as_f64().unwrap() - 2.0).abs() < 1e-9, "{shown_after}");
    }

    #[test]
    fn edit_journal_step_atomic_rollback_on_downstream_failure() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 3, "xyz": [0, 1, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 4, "xyz": [0, 0, 1]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("model.set.create", &json!({"name": "All", "elements": [1]})).unwrap();
        s.execute("model.section.create", &json!({"name": "Solid", "set": "All", "material": "Steel", "kind": {"type": "solid"}})).unwrap();

        let before_model = s.model.clone();
        let before_journal = s.journal.clone();
        let before_rev = s.revision();
        let before_undo = s.undo_depth();

        // Rename "Steel" to "Iron" in step 0 -> downstream step 8 (`model.section.create`) must fail.
        let err = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Iron", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("step 8") && msg.contains("model.section.create"), "{msg}");
        assert_eq!(s.model, before_model);
        assert_eq!(s.journal, before_journal);
        assert_eq!(s.revision(), before_rev);
        assert_eq!(s.undo_depth(), before_undo);
    }

    #[test]
    fn edit_journal_step_hostile_inputs_and_cancellation() {
        let mut s = Session::default();
        for (l, xyz) in [(1, [0, 0, 0]), (2, [1, 0, 0]), (3, [0, 1, 0]), (4, [0, 0, 1])] {
            s.execute("mesh.node.add", &json!({"label": l, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("mesh.clear", &json!({})).unwrap();
        let clear_idx = s.journal.len() - 1;
        let before_rev = s.revision();

        for bad in [
            json!({}),
            json!({"index": -1, "params": {}}),
            json!({"index": 1.5, "params": {}}),
            json!({"index": "0", "params": {}}),
            json!({"index": 99, "params": {}}),
            json!({"index": u64::MAX, "params": {}}),
            json!({"index": 1_000_000_001_u64, "params": {}}),
            json!({"index": 0, "params": []}),
            json!({"index": 0, "params": {"label": 1, "xyz": [0, 0, 0]}, "discard_redo": "true"}),
            json!({"index": 0, "params": {"label": 1, "xyz": [0, 0, 0], "bogus": 1}}),
            json!({"index": 0, "params": {"label": 0, "xyz": [0, 0, 0]}}),
            json!({"index": clear_idx, "params": {}}), // mesh.clear has empty form -> non-editable
        ] {
            assert!(s.execute("edit.journal.step", &bad).is_err(), "{bad}");
        }
        assert!(matches!(
            s.execute("edit.journal.step", &json!({"index": u64::MAX, "params": {}})),
            Err(crate::EngineError::Param(_) | crate::EngineError::Params(_))
        ));
        assert_eq!(s.revision(), before_rev);

        // Progress cancellation stops replay cleanly without mutating the session.
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        let err = fieldcraft_model::progress::scoped(Some(progress), || {
            s.execute("edit.journal.step", &json!({"index": 0, "params": {"label": 1, "xyz": [2, 0, 0]}}))
        })
        .unwrap_err();
        assert!(err.is_cancelled(), "{err}");
        assert_eq!(s.revision(), before_rev);
    }

    #[test]
    fn edit_journal_step_refuses_beyond_history_on_deck_read_in_memory_and_reopened() {
        let dir = crate::tests::TempDir::new();
        let inp_path = dir.path().join("plate.inp");
        std::fs::write(
            &inp_path,
            "*NODE\n1, 0., 0., 0.\n2, 1., 0., 0.\n3, 0., 1., 0.\n4, 0., 0., 1.\n\
             *ELEMENT, TYPE=C3D4, ELSET=EALL\n1, 1, 2, 3, 4\n\
             *MATERIAL, NAME=DECKMAT\n*ELASTIC\n210000., 0.3\n",
        )
        .unwrap();

        let mut s = Session::default();
        s.execute("deck.read", &json!({"format": "abaqus", "path": inp_path.to_str().unwrap()})).unwrap();
        s.execute("model.material.create", &json!({"name": "Extra", "elastic": {"type": "isotropic", "young": 100_000, "poisson": 0.3}})).unwrap();
        assert_eq!(s.model.nodes().len(), 4);
        assert_eq!(s.model.elements().len(), 1);
        assert!(s.model.material("DECKMAT").is_some());
        assert!(s.model.set("EALL").is_some());

        // Saved & reopened (`undo_depth == (0, 0)`): BEYOND_HISTORY edit must fail and preserve the imported model.
        let model_path = dir.path().join("imported.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        assert_eq!(reopened.undo_depth(), (0, 0));
        let err_reopened = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Extra", "elastic": {"type": "isotropic", "young": 120_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(!err_reopened.to_string().is_empty());
        assert_eq!(reopened.model.nodes().len(), 4);
        assert_eq!(reopened.model.elements().len(), 1);
        assert!(reopened.model.material("DECKMAT").is_some());
        assert!(reopened.model.set("EALL").is_some());

        // In-memory after clearing undo history: `non_journalled_base` refuses immediately.
        s.clear_history();
        assert_eq!(s.undo_depth(), (0, 0));
        let err_mem = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Extra", "elastic": {"type": "isotropic", "young": 120_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err_mem.to_string().contains("solver deck"), "{err_mem}");
        assert_eq!(s.model.nodes().len(), 4);
        assert_eq!(s.model.elements().len(), 1);
        assert!(s.model.material("DECKMAT").is_some());
        assert!(s.model.set("EALL").is_some());
    }

    #[test]
    fn edit_journal_step_baseline_check_honours_cancel_and_revalidates() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let make_design = |len: u32| {
            fieldcraft_geometry::script_design(
                &json!({"commands": [{"command": "solid.box", "params": {"length": len, "width": 20, "height": 10, "body_name": "Base"}}]})
                    .to_string(),
            )
            .unwrap()
        };
        std::fs::write(&design_path, make_design(40)).unwrap();

        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}})).unwrap();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        let file_path = dir.path().join("model.fieldcraft");
        s.execute("file.save_as", &json!({"path": file_path.to_str().unwrap()})).unwrap();

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": file_path.to_str().unwrap()})).unwrap();
        let before_rev = reopened.revision();

        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        let err = fieldcraft_model::progress::scoped(Some(progress), || {
            reopened.execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Al", "elastic": {"type": "isotropic", "young": 72_000, "poisson": 0.33}}}),
            )
        })
        .unwrap_err();
        assert!(err.is_cancelled(), "{err}");
        assert_eq!(reopened.revision(), before_rev);

        reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Al", "elastic": {"type": "isotropic", "young": 72_000, "poisson": 0.33}}}),
            )
            .unwrap();

        // Evict undo history and overwrite the design file on disk -> the next from_start edit must revalidate and refuse.
        reopened.set_undo_memory(0);
        assert_eq!(reopened.undo_depth(), (0, 0));
        std::fs::write(&design_path, make_design(80)).unwrap();
        let err_changed = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Al", "elastic": {"type": "isotropic", "young": 75_000, "poisson": 0.33}}}),
            )
            .unwrap_err();
        assert!(err_changed.to_string().contains("does not reproduce the current"), "{err_changed}");
    }

    #[test]
    fn edit_journal_step_live_path_preserves_document_identity_across_new_model_open() {
        let dir = crate::tests::TempDir::new();
        let design1 = dir.path().join("p1.solidcraft");
        let design2 = dir.path().join("p2.solidcraft");
        for (path, len) in [(&design1, 40), (&design2, 60)] {
            let bytes = fieldcraft_geometry::script_design(
                &json!({"commands": [{"command": "solid.box", "params": {"length": len, "width": 20, "height": 10, "body_name": "Base"}}]})
                    .to_string(),
            )
            .unwrap();
            std::fs::write(path, &bytes).unwrap();
        }
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design1.to_str().unwrap(), "model": "new"})).unwrap();
        let model_path = dir.path().join("doc.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        let saved_opened = s.opened();
        let saved_path = s.path.clone();
        let saved_rev = s.saved_revision;

        let reply = s.execute("edit.journal.step", &json!({"index": 0, "params": {"path": design2.to_str().unwrap(), "model": "new"}})).unwrap();
        assert_eq!(reply["from_start"], false);
        assert_eq!(s.opened(), saved_opened);
        assert_eq!(s.path, saved_path);
        assert_eq!(s.saved_revision, saved_rev);
    }

    #[test]
    fn rolled_back_rod_requires_explicit_redo_discard() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "rod2", "nodes": [1, 2]})).unwrap();
        let mut edit = json!({"index": 0, "params": {"label": 3, "xyz": [0, 0, 0]}});
        let active = s.execute("edit.journal.step", &edit).unwrap_err();
        assert!(active.to_string().contains("downstream step 3"), "{active}");
        s.execute("edit.roll", &json!({"to": 2})).unwrap();
        let before = (s.model.clone(), s.journal.clone(), s.revision(), s.undo_depth());
        let conflict = s.execute("edit.journal.step", &edit).unwrap_err();
        assert!(conflict.to_string().contains("redo step 3 (mesh.element.add)"), "{conflict}");
        assert_eq!((s.model.clone(), s.journal.clone(), s.revision(), s.undo_depth()), before);

        edit["discard_redo"] = json!(true);
        let reply = s.execute("edit.journal.step", &edit).unwrap();
        assert_eq!(reply["discarded_redo"], 1);
        assert_eq!(s.undo_depth(), (2, 0));
        assert!(s.model.node(1).is_none() && s.model.node(3).is_some());
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (2, 1));
        assert_eq!(s.model, before.0);
        assert_eq!(s.journal, before.1);
        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (2, 0));
        assert!(s.model.node(3).is_some());
        s.execute("edit.undo", &json!({})).unwrap();
        s.execute("edit.roll", &json!({"to": 3})).unwrap();
        assert!(s.model.element(1).is_some());
        assert!(s.execute("edit.journal.step", &edit).is_err());
    }

    #[test]
    fn edit_journal_step_while_rolled_back_preserves_and_replays_redo_entries() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();

        // Roll back to step 1 so steps 1 and 2 sit in `redo`.
        s.execute("edit.undo", &json!({"count": 2})).unwrap();
        assert_eq!(s.undo_depth(), (1, 2));
        assert!(s.model.node(1).is_none() && s.model.node(2).is_none());

        let reply = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 215_000, "poisson": 0.3}}}),
            )
            .unwrap();
        assert_eq!(reply["replayed"], 3);
        assert_eq!(s.journal.len(), 3);
        assert_eq!(s.undo_depth(), (3, 0));
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 215_000e6).abs() < 1e-3);
        assert!(s.model.node(1).is_some() && s.model.node(2).is_some());

        // `edit.undo` restores the pre-edit rolled-back model, journal, and redo stack; `edit.redo`
        // re-applies the edit and preserves full live undo history.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.journal.len(), 1);
        assert_eq!(s.undo_depth(), (1, 2));
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 200_000e6).abs() < 1e-3);
        assert!(s.model.node(1).is_none() && s.model.node(2).is_none());

        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.journal.len(), 3);
        assert_eq!(s.undo_depth(), (3, 0));
        assert!(s.model.node(1).is_some() && s.model.node(2).is_some());

        // Undoing back to the rolled-back state and then undoing the remaining command works too.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.journal.len(), 1);
        assert_eq!(s.undo_depth(), (1, 2));
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.journal.len(), 0);
        assert_eq!(s.undo_depth(), (0, 3));
    }

    #[test]
    fn edit_journal_step_undo_and_redo_revert_and_reapply_edit() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();

        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();
        assert!(s.can_undo());
        assert!(!s.can_redo());

        // Consecutive edit.
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 220_000, "poisson": 0.3}}}),
        )
        .unwrap();

        let r1 = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(r1["undone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);
        assert!(s.can_redo());

        let r2 = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(r2["undone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 200_000e6).abs() < 1e-3);
        assert_eq!(s.journal.len(), 2);

        let r3 = s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(r3["redone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);

        // BEYOND_HISTORY edit undo/redo also updates `can_undo`/`can_redo` even when `undo_depth == (0, 0)`.
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("beyond.fieldcraft");
        s.execute("file.save_as", &json!({"path": path.to_str().unwrap()})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        assert!(!reopened.can_undo());
        reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 230_000, "poisson": 0.3}}}),
            )
            .unwrap();
        assert!(reopened.can_undo());
        reopened.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(reopened.undo_depth(), (0, 0));
        assert!(!reopened.can_undo());
        assert!(reopened.can_redo());
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = reopened.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);
        reopened.execute("edit.redo", &json!({})).unwrap();
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = reopened.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 230_000e6).abs() < 1e-3);
    }

    #[test]
    fn edit_journal_step_undo_after_subsequent_command_undoes_new_command_then_edit() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        assert_eq!(s.journal.len(), 2);

        // First undo pops `mesh.node.add`, keeping the edited material.
        let r1 = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(r1["undone"], "mesh.node.add");
        assert_eq!(s.journal.len(), 1);
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);

        // Second undo reverts the Step 0 edit.
        let r2 = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(r2["undone"], "edit.journal.step");
        assert_eq!(s.journal.len(), 1);
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 200_000e6).abs() < 1e-3);

        // Redo restores the Step 0 edit.
        assert_eq!(s.execute("edit.redo", &json!({})).unwrap()["redone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);
    }

    #[test]
    fn timeline_roll_after_edit_walks_one_to_one_cleanly() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();

        let roll_back = s.execute("edit.roll", &json!({"to": 1})).unwrap();
        assert_eq!(roll_back["rolled_to"], 1);
        assert_eq!(s.journal.len(), 1);
        assert!(s.model.node(1).is_none());
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 210_000e6).abs() < 1e-3);
        let roll_fwd = s.execute("edit.roll", &json!({"to": 2})).unwrap();
        assert_eq!(roll_fwd["rolled_to"], 2);
        assert_eq!(s.journal.len(), 2);

        // Back at the post-edit revision, normal undo still reverts the edit.
        let revert = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(revert["undone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Steel").unwrap().elastic.as_ref() else {
            panic!("expected isotropic Steel");
        };
        assert!((young - 200_000e6).abs() < 1e-3);
    }

    #[test]
    fn edit_journal_step_beyond_history_refuses_mismatched_model_or_changed_design() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes1 = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes1).unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [1, 0, 0]})).unwrap();

        let model_path = dir.path().join("plate.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap()})).unwrap();

        // Case A: design file changed on disk after `file.open` -> baseline does not reproduce `s.design`.
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        let bytes2 = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 80, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes2).unwrap();
        let err = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 1, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce"), "{err}");

        // Restore original design, mutate a node coordinate directly -> baseline refuses model mismatch.
        std::fs::write(&design_path, &bytes1).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        reopened.model.set_node(99, [9.0, 0.0, 0.0]).unwrap();
        let err = reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 1, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce the current model"), "{err}");

        // Case B (`jyviko` #1): saved model with `geometry.open` + `mesh.tet.generate`, then the
        // design changes on disk *before* `file.open` -> replaying remeshes to a different mesh,
        // so beyond-history edit must refuse.
        let mut meshed = Session::default();
        meshed.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        meshed.execute("mesh.tet.generate", &json!({"size": 20.0})).unwrap();
        meshed
            .execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}}))
            .unwrap();
        let meshed_path = dir.path().join("meshed.fieldcraft");
        meshed.execute("file.save_as", &json!({"path": meshed_path.to_str().unwrap()})).unwrap();
        std::fs::write(&design_path, &bytes2).unwrap();
        let mut reopened_meshed = Session::default();
        reopened_meshed.execute("file.open", &json!({"path": meshed_path.to_str().unwrap()})).unwrap();
        let err = reopened_meshed
            .execute(
                "edit.journal.step",
                &json!({"index": 2, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce the current model"), "{err}");
    }

    #[test]
    fn edit_journal_step_uses_script_input_units() {
        let mut s = Session::default();
        // Display units are millimetres (default), while script header specifies SI metres.
        let script = json!({
            "units": "m-kg-s-N-Pa",
            "commands": [
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [1.0, 0.0, 0.0]}},
                {"command": "edit.journal.step", "params": {"index": 0, "params": {"label": 1, "xyz": [2.0, 0.0, 0.0]}}}
            ]
        });
        s.run_script(&script).unwrap();
        let x_m = s.model.node(1).unwrap().xyz[0];
        assert!((x_m - 2.0).abs() < 1e-12, "script m-kg-s-N-Pa xyz=[2,0,0] must be 2.0 m, got {x_m}");
    }

    #[test]
    fn edit_journal_step_embedded_fallback_respects_folder_roots() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes).unwrap();
        let stl_path = dir.path().join("tri.stl");
        std::fs::write(
            &stl_path,
            "solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 10 0 0\nvertex 0 10 0\nendloop\nendfacet\nendsolid t\n",
        )
        .unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        s.execute("geometry.import.mesh", &json!({"path": stl_path.to_str().unwrap()})).unwrap();
        let model_path = dir.path().join("packed.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap(), "geometry": "embed"})).unwrap();

        std::fs::remove_file(&design_path).unwrap();
        std::fs::remove_file(&stl_path).unwrap();

        // Restrict file access to a different directory so `design_path` / `stl_path` are refused.
        let other = crate::tests::TempDir::new();
        let mut confined = Session::default();
        confined.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        confined.file_access = fieldcraft_io::roots::Roots::new(Some(other.path()), Some(other.path())).unwrap();
        let err_design = confined.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap_err();
        assert!(matches!(err_design, crate::EngineError::File(fieldcraft_io::Error::Refused(_))), "{err_design}");
        let err_mesh = confined.execute("geometry.import.mesh", &json!({"path": stl_path.to_str().unwrap()})).unwrap_err();
        assert!(matches!(err_mesh, crate::EngineError::File(fieldcraft_io::Error::Refused(_))), "{err_mesh}");
    }

    #[test]
    fn edit_journal_step_undo_memory_prunes_unreachable_and_keeps_live_undo() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();

        // Edit Step 0, roll back 1 step, then run a new command -> the old edit snapshot is unreachable and pruned.
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();
        assert_eq!(s.edit_undo_len(), 1);
        s.execute("edit.roll", &json!({"to": 2})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 3, "xyz": [2, 0, 0]})).unwrap();
        assert_eq!(s.edit_undo_len(), 0);

        // Consecutive last-step edits keep the live undo stack intact and respect tight memory limits.
        let mut s2 = Session::default();
        s2.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        for l in 1..=20 {
            s2.execute("mesh.node.add", &json!({"label": l, "xyz": [l, 0, 0]})).unwrap();
        }
        // Budget enough for ~14 live steps + 1 edit snapshot (~60% in live undo), so an edit
        // must NOT wipe the live post-edit undo stack.
        s2.set_undo_memory(25_000);
        assert!(s2.undo_depth().0 >= 5, "{}", s2.undo_depth().0);
        let edit_idx = s2.journal.len() - 1;
        s2.execute("edit.journal.step", &json!({"index": edit_idx, "params": {"label": 20, "xyz": [50, 0, 0]}})).unwrap();
        assert!(s2.undo_depth().0 >= 5, "live post-edit undo stack must stay intact: {:?}", s2.undo_depth());
        s2.execute("edit.undo", &json!({})).unwrap();
        assert!(s2.undo_depth().0 >= 5, "last-step edit undo preserves live undo stack: {:?}", s2.undo_depth());
        assert!((s2.model.node(20).unwrap().xyz[0] - 0.020).abs() < 1e-12);
    }

    #[test]
    fn edit_journal_step_preserves_hidden_body_on_full_replay() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes).unwrap();

        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap()})).unwrap();
        s.execute("view.hide", &json!({"items": [{"kind": "body", "name": "Base"}]})).unwrap();
        let saved_hidden = s.view.hidden.clone();
        assert!(!saved_hidden.is_empty());

        let path = dir.path().join("hidden.fieldcraft");
        s.execute("file.save_as", &json!({"path": path.to_str().unwrap()})).unwrap();

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        assert_eq!(reopened.view.hidden, saved_hidden);

        reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 215_000, "poisson": 0.3}}}),
            )
            .unwrap();
        assert_eq!(reopened.view.hidden, saved_hidden, "hidden body must remain hidden after full replay");
    }

    #[test]
    fn edit_roll_command_walks_journal_and_rejects_out_of_range() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        assert_eq!(s.execute("edit.roll", &json!({"to": 0})).unwrap()["rolled_to"], 0);
        assert_eq!(s.journal.len(), 0);
        assert_eq!(s.undo_depth(), (0, 2));
        assert_eq!(s.execute("edit.roll", &json!({"to": 2})).unwrap()["rolled_to"], 2);
        assert_eq!(s.journal.len(), 2);
        assert!(s.execute("edit.roll", &json!({"to": 3})).is_err());
        assert!(s.execute("edit.roll", &json!({"to": -1})).is_err());
    }

    #[test]
    fn edit_roll_reaches_target_without_intermediate_trim_failure() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        s.set_undo_memory(64);
        assert_eq!(s.undo_depth(), (2, 0));

        assert_eq!(s.execute("edit.roll", &json!({"to": 0})).unwrap()["rolled_to"], 0);
        assert_eq!(s.journal.len(), 0);
    }

    #[test]
    fn edit_journal_step_undo_restores_cleared_external_results() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes).unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap(), "model": "keep"})).unwrap();
        let model_path = dir.path().join("with_ext.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap()})).unwrap();

        let example = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip");
        s.execute("results.import.vtu", &json!({"path": example.join("start.vtu")})).unwrap();
        let ext_gen = s.external_generation();
        assert!(s.external_results().is_some());
        assert_ne!(ext_gen, 0);

        s.execute("edit.journal.step", &json!({"index": 0, "params": {"path": design_path.to_str().unwrap(), "model": "new"}})).unwrap();
        assert!(s.external_results().is_none());
        assert_eq!(s.path.as_deref(), Some(model_path.to_str().unwrap()));

        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.external_results().is_some());
        assert_eq!(s.external_generation(), ext_gen);
        assert_eq!(s.path.as_deref(), Some(model_path.to_str().unwrap()));

        s.execute("edit.redo", &json!({})).unwrap();
        assert!(s.external_results().is_none());
        assert_eq!(s.path.as_deref(), Some(model_path.to_str().unwrap()));
    }

    #[test]
    fn geometry_open_directory_path_does_not_fall_back_to_embedded() {
        let dir = crate::tests::TempDir::new();
        let mut s = Session::default();
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        let sha = fieldcraft_io::SourceFile::of("dir", &bytes).unwrap().sha256().to_string();
        s.embedded.insert(sha.clone(), std::sync::Arc::new(bytes));
        s.embedded_design_paths.insert(dir.path().to_string_lossy().into_owned(), sha);

        let err = s.execute("geometry.open", &json!({"path": dir.path().to_str().unwrap()})).unwrap_err();
        assert!(matches!(err, crate::EngineError::File(fieldcraft_io::Error::Io(_))), "{err}");
    }

    #[test]
    fn verify_committed_sources_refuses_changed_source_when_path_unchanged() {
        let a = fieldcraft_io::SourceFile::of("a.solidcraft", b"aaa").unwrap();
        let b = fieldcraft_io::SourceFile::of("a.solidcraft", b"bbb").unwrap();
        let verified = fieldcraft_io::Geometry { design: Some(a), meshes: Vec::new() };
        let committed = fieldcraft_io::Geometry { design: Some(b), meshes: Vec::new() };
        let journal = vec![
            ("geometry.open".to_string(), json!({"path": "a.solidcraft", "model": "keep"})),
            ("model.material.create".to_string(), json!({"name": "Steel"})),
        ];

        let err = super::verify_committed_sources(
            &journal,
            1,
            "model.material.create",
            &json!({"name": "Steel"}),
            &json!({"name": "Al"}),
            &verified,
            &committed,
        )
        .unwrap_err();
        assert!(err.to_string().contains("design file changed during replay"), "{err}");

        assert!(
            super::verify_committed_sources(
                &journal,
                0,
                "geometry.open",
                &json!({"path": "a.solidcraft", "model": "keep"}),
                &json!({"path": "b.solidcraft", "model": "keep"}),
                &verified,
                &committed,
            )
            .is_ok()
        );
    }

    #[test]
    fn verify_committed_sources_checks_other_mesh_imports_when_one_import_path_changes() {
        let m_a = fieldcraft_io::SourceFile::of("a.stl", b"mesh-a").unwrap();
        let m_b = fieldcraft_io::SourceFile::of("b.stl", b"mesh-b").unwrap();
        let m_c = fieldcraft_io::SourceFile::of("c.stl", b"mesh-c").unwrap();
        let m_b_changed = fieldcraft_io::SourceFile::of("b.stl", b"mesh-b-v2").unwrap();
        let journal =
            vec![("geometry.import.mesh".to_string(), json!({"path": "a.stl"})), ("geometry.import.mesh".to_string(), json!({"path": "b.stl"}))];
        let verified = fieldcraft_io::Geometry { design: None, meshes: vec![m_a, m_b.clone()] };
        let ok_committed = fieldcraft_io::Geometry { design: None, meshes: vec![m_c.clone(), m_b] };
        assert!(
            super::verify_committed_sources(
                &journal,
                0,
                "geometry.import.mesh",
                &json!({"path": "a.stl"}),
                &json!({"path": "c.stl"}),
                &verified,
                &ok_committed,
            )
            .is_ok()
        );

        let bad_committed = fieldcraft_io::Geometry { design: None, meshes: vec![m_c, m_b_changed] };
        let err = super::verify_committed_sources(
            &journal,
            0,
            "geometry.import.mesh",
            &json!({"path": "a.stl"}),
            &json!({"path": "c.stl"}),
            &verified,
            &bad_committed,
        )
        .unwrap_err();
        assert!(err.to_string().contains("imported mesh file changed during replay"), "{err}");
    }

    #[test]
    fn undo_edit_matches_current_revision_after_roll_back() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}})).unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}}}),
        )
        .unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("edit.journal.step", &json!({"index": 1, "params": {"label": 1, "xyz": [2, 0, 0]}})).unwrap();

        assert_eq!(s.execute("edit.roll", &json!({"to": 1})).unwrap()["rolled_to"], 1);
        assert_eq!(s.journal.len(), 1);

        let undone = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(undone["undone"], "edit.journal.step");
        assert_eq!(s.journal.len(), 1);
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Mat").unwrap().elastic.as_ref() else {
            panic!("expected isotropic");
        };
        assert_eq!(*young, 210_000.0e6);

        let redone = s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(redone["redone"], "edit.journal.step");
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Mat").unwrap().elastic.as_ref() else {
            panic!("expected isotropic");
        };
        assert_eq!(*young, 70_000.0e6);
    }

    #[test]
    fn live_replay_refuses_changed_design_file_on_disk() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes_40 = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        let bytes_80 = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 80, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes_40).unwrap();

        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}})).unwrap();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap(), "model": "keep"})).unwrap();

        std::fs::write(&design_path, &bytes_80).unwrap();
        let err = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce"), "{err}");

        std::fs::write(&design_path, &bytes_40).unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}}}),
        )
        .unwrap();
        let Some(fieldcraft_model::Elastic::Isotropic { young, .. }) = s.model.material("Mat").unwrap().elastic.as_ref() else {
            panic!("expected isotropic");
        };
        assert_eq!(*young, 70_000.0e6);
    }

    #[test]
    fn rolled_back_packed_mesh_import_replays_after_earlier_edit() {
        let dir = crate::tests::TempDir::new();
        let stl_path = dir.path().join("tri.stl");
        let stl = b"solid s\n  facet normal 0 0 1\n    outer loop\n      vertex 0 0 0\n      vertex 1 0 0\n      vertex 0 1 0\n    endloop\n  endfacet\nendsolid s\n";
        std::fs::write(&stl_path, stl).unwrap();

        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}})).unwrap();
        s.execute("geometry.import.mesh", &json!({"path": stl_path.to_str().unwrap()})).unwrap();
        let model_path = dir.path().join("packed_mesh.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_str().unwrap(), "geometry": "embed"})).unwrap();
        std::fs::remove_file(&stl_path).unwrap();

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_str().unwrap()})).unwrap();
        reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 150_000, "poisson": 0.32}}}),
            )
            .unwrap();
        reopened.execute("edit.roll", &json!({"to": 1})).unwrap();
        assert_eq!(reopened.surfaces.len(), 0);

        reopened
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 70_000, "poisson": 0.33}}}),
            )
            .unwrap();
        assert_eq!(reopened.journal.len(), 2);
        assert_eq!(reopened.surfaces.len(), 1);
    }

    #[test]
    fn oversized_edit_snapshot_is_dropped_before_evicting_command_undo() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.set_undo_memory(64);
        assert_eq!(s.undo_depth(), (1, 0));

        s.execute("edit.journal.step", &json!({"index": 0, "params": {"label": 1, "xyz": [1, 0, 0]}})).unwrap();
        assert_eq!(s.undo_depth(), (1, 0));
        assert_eq!(s.edit_undo_len(), 0);
    }

    #[test]
    fn populate_embedded_paths_rejects_mismatched_mesh_aliases() {
        let stl = b"solid s\n  facet normal 0 0 1\n    outer loop\n      vertex 0 0 0\n      vertex 1 0 0\n      vertex 0 1 0\n    endloop\n  endfacet\nendsolid s\n";
        let extra = fieldcraft_io::SourceFile::of("/orig/extra.stl", b"extra").unwrap();
        let real = fieldcraft_io::SourceFile::of("/orig/real.stl", stl).unwrap();

        let mut s = Session::default();
        s.embedded.insert(extra.sha256().to_string(), std::sync::Arc::new(b"extra".to_vec()));
        s.embedded.insert(real.sha256().to_string(), std::sync::Arc::new(stl.to_vec()));
        let sources = fieldcraft_io::Geometry { design: None, meshes: vec![extra, real.clone()] };
        let journal = vec![("geometry.import.mesh".to_string(), json!({"path": "/moved/real.stl"}))];
        s.populate_embedded_paths(&sources, &journal);
        assert!(s.embedded_mesh_bytes("/moved/real.stl").is_none());

        let mut s2 = Session::default();
        s2.embedded.insert(real.sha256().to_string(), std::sync::Arc::new(stl.to_vec()));
        let sources2 = fieldcraft_io::Geometry { design: None, meshes: vec![real] };
        let mismatched = vec![("geometry.import.mesh".to_string(), json!({"path": "/moved/other.stl"}))];
        s2.populate_embedded_paths(&sources2, &mismatched);
        assert!(s2.embedded_mesh_bytes("/moved/other.stl").is_none());

        let matching = vec![("geometry.import.mesh".to_string(), json!({"path": "/moved/real.stl"}))];
        s2.populate_embedded_paths(&sources2, &matching);
        assert!(s2.embedded_mesh_bytes("/moved/real.stl").is_some());
    }

    #[test]
    fn edit_undo_redo_undo_keeps_live_undo_history_and_roll() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();

        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 215_000, "poisson": 0.3}}}),
        )
        .unwrap();
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));
        assert_eq!(s.execute("edit.roll", &json!({"to": 2})).unwrap()["rolled_to"], 2);
        assert_eq!(s.execute("edit.roll", &json!({"to": 3})).unwrap()["rolled_to"], 3);

        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));
        assert_eq!(s.execute("edit.roll", &json!({"to": 2})).unwrap()["rolled_to"], 2);
        assert_eq!(s.execute("edit.roll", &json!({"to": 3})).unwrap()["rolled_to"], 3);

        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));
        let step_undo = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(step_undo["undone"], "mesh.node.add");
        assert_eq!(s.journal.len(), 2);
        assert_eq!(s.undo_depth(), (2, 1));
    }

    fn orphan_mesh(x1: f64) -> String {
        format!(
            "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n\
                 $Nodes\n1 4 17 20\n3 1 0 4\n17\n18\n19\n20\n0 0 0\n{x1} 0 0\n0 1 0\n0 0 1\n$EndNodes\n\
                 $Elements\n1 1 1 1\n3 1 4 1\n1 17 18 19 20\n$EndElements\n"
        )
    }

    #[test]
    fn undo_edit_restores_the_entire_redo_branch_without_the_import_file() {
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("a.msh");
        std::fs::write(&path, orphan_mesh(1.0)).unwrap();
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.import.orphan", &json!({"path": path})).unwrap();
        let original = (s.model.clone(), s.journal.clone(), s.revision());
        s.execute("edit.roll", &json!({"to": 1})).unwrap();
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(s.execute("edit.undo", &json!({})).unwrap()["redo"], 2);
        assert_eq!(s.execute("edit.redo", &json!({})).unwrap()["redone"], "edit.journal.step");
        assert_eq!(s.execute("edit.undo", &json!({})).unwrap()["redo"], 2);
        s.execute("edit.roll", &json!({"to": 3})).unwrap();
        assert_eq!((s.model.clone(), s.journal.clone(), s.revision()), original);
    }

    #[test]
    fn live_replay_refuses_changed_orphan_mesh_on_disk() {
        let dir = crate::tests::TempDir::new();
        let msh_path = dir.path().join("a.msh");
        std::fs::write(&msh_path, orphan_mesh(1.0)).unwrap();

        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.import.orphan", &json!({"path": msh_path.to_str().unwrap()})).unwrap();
        s.execute("model.set.create", &json!({"name": "S", "nodes": [17, 18]})).unwrap();
        let before_model = s.model.clone();
        let before_rev = s.revision();

        std::fs::write(&msh_path, orphan_mesh(2.0)).unwrap();
        let err = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce the current model"), "{err}");
        assert_eq!(s.model, before_model);
        assert_eq!(s.revision(), before_rev);

        // Also refuse when the modified `mesh.import.orphan` is rolled back into `redo`.
        s.execute("edit.roll", &json!({"to": 1})).unwrap();
        let rolled_rev = s.revision();
        let err_redo = s
            .execute(
                "edit.journal.step",
                &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err_redo.to_string().contains("does not reproduce the current model"), "{err_redo}");
        assert_eq!(s.revision(), rolled_rev);

        // Explicit discard skips the unavailable redo source. Undo must still restore the original import and set.
        std::fs::remove_file(&msh_path).unwrap();
        let reply = s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}, "discard_redo": true}),
        ).unwrap();
        assert_eq!(reply["discarded_redo"], 2);
        assert_eq!(s.execute("edit.undo", &json!({})).unwrap()["redo"], 2);
        s.execute("edit.roll", &json!({"to": 3})).unwrap();
        assert_eq!(s.model, before_model);
        assert_eq!(s.revision(), before_rev);
    }

    #[test]
    fn live_replay_refuses_changed_initial_field_file_on_disk() {
        let dir = crate::tests::TempDir::new();
        let src_path = dir.path().join("source.fieldcraft");
        let build_source = |hot_temp: f64| {
            let mut src = Session::default();
            let corners = [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [1.0, 1.0, 1.0],
                [0.0, 1.0, 1.0],
            ];
            let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
            src.run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.block", "params": {"body": "B", "kind": "hex8", "corners": corners, "divisions": [2, 1, 1], "faces": faces}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
                {"command": "model.set.create", "params": {"name": "f6", "geometry": [{"body": "B", "face": "f6"}]}},
                {"command": "model.set.create", "params": {"name": "f4", "geometry": [{"body": "B", "face": "f4"}]}},
                {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}, "thermal": {"conductivity": 45, "expansion": 1.2e-5, "reference_temperature": 293.15}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
                {"command": "model.boundary_condition.create", "params": {"name": "Cold", "type": "temperature", "target": {"set": "f6"}, "value": 300}},
                {"command": "model.boundary_condition.create", "params": {"name": "Hot", "type": "temperature", "target": {"set": "f4"}, "value": hot_temp}},
                {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Cold", "Hot"]}},
            ]))
            .unwrap();
            src.execute("solve.heat", &json!({"step": "Heat"})).unwrap();
            src.execute("file.save", &json!({"path": src_path.to_str().unwrap()})).unwrap();
        };
        build_source(400.0);

        let mut target = Session::default();
        let corners =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        target
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "mesh.block", "params": {"body": "B", "kind": "hex8", "corners": corners, "divisions": [1, 1, 1]}},
                {"command": "model.initial_field.map", "params": {"name": "T0", "quantity": "temperature", "file": src_path.to_str().unwrap(), "step": "Heat"}},
            ]))
            .unwrap();
        let mat_idx = target.journal.iter().position(|(c, _)| c == "model.material.create").unwrap();
        let before_model = target.model.clone();
        let before_rev = target.revision();

        build_source(600.0);
        let err = target
            .execute(
                "edit.journal.step",
                &json!({"index": mat_idx, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}}}),
            )
            .unwrap_err();
        assert!(err.to_string().contains("does not reproduce the current model"), "{err}");
        assert_eq!(target.model, before_model);
        assert_eq!(target.revision(), before_rev);
    }

    #[test]
    fn replay_sessions_respect_undo_memory_budget_and_zero_headroom() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.3}})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();

        // `None` and `Some(0)` both disable undo recording on replay sessions.
        for budget in [None, Some(0)] {
            let mut r = super::prepare_replay_session(&s, budget);
            r.execute("mesh.node.add", &json!({"label": 3, "xyz": [2, 0, 0]})).unwrap();
            assert_eq!(r.undo_depth(), (0, 0));
            assert_eq!(r.history_bytes(), 0);
        }

        // Last-step edit keeps full live undo without recording replay undo steps.
        let last_idx = s.journal.len() - 1;
        s.execute("edit.journal.step", &json!({"index": last_idx, "params": {"label": 2, "xyz": [5, 0, 0]}})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));
        assert!(s.history_bytes() <= s.undo_limit());

        // Zero-headroom budget (`history_bytes() >= undo_limit()`): earlier-step edit still succeeds
        // and never exceeds `undo_limit()`.
        let limit = s.history_bytes();
        s.set_undo_memory(limit);
        s.execute(
            "edit.journal.step",
            &json!({"index": 0, "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}}),
        )
        .unwrap();
        assert!(s.history_bytes() <= s.undo_limit());
    }

    #[test]
    fn edit_journal_step_refuses_an_edit_that_leaves_a_step_changing_nothing() {
        let mut s = Session::default();
        for (label, xyz) in [(1, [0, 0, 0]), (2, [1, 0, 0]), (3, [0, 1, 0]), (4, [0, 0, 1])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        let mv = json!({"nodes": [1], "by": [-0.1, 0, 0], "on_geometry": false, "guard": "none"});
        s.execute("mesh.node.move", &mv).unwrap();
        s.execute("mesh.node.add", &json!({"label": 5, "xyz": [5, 0, 0]})).unwrap();
        let before = (s.model.clone(), s.journal.clone(), s.undo_depth());

        let err = s
            .execute("edit.journal.step", &json!({"index": 5, "params": {"nodes": [1], "by": [0, 0, 0], "on_geometry": false, "guard": "none"}}))
            .unwrap_err();
        assert!(err.to_string().contains("no longer changes the model"), "{err}");
        assert_eq!((s.model.clone(), s.journal.clone(), s.undo_depth()), before, "the session is unchanged");
    }

    #[test]
    fn edit_undo_keeps_results_imported_after_the_edit() {
        let dir = crate::tests::TempDir::new();
        let design_path = dir.path().join("plate.solidcraft");
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&design_path, &bytes).unwrap();
        let vtu = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip/start.vtu");

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path.to_str().unwrap(), "model": "keep"})).unwrap();
        s.execute("results.import.vtu", &json!({"path": vtu})).unwrap();
        s.execute("edit.journal.step", &json!({"index": 0, "params": {"path": design_path.to_str().unwrap(), "model": "new"}})).unwrap();
        assert!(s.external_results().is_none());

        s.execute("results.import.vtu", &json!({"path": vtu})).unwrap();
        let imported = s.external_generation();
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.external_results().is_some(), "results imported after the edit stay");
        assert_eq!(s.external_generation(), imported);
        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.external_generation(), imported);
    }
}
