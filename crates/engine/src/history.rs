//! Undo and redo on the command journal.
//!
//! Every journalled command leaves an undo step: the state before it (model, design, surfaces
//! and their sources). `edit.undo` puts that state back and moves the command from the end of the
//! journal onto the redo stack with the state it led to; `edit.redo` does the opposite. So the
//! journal always replays to the current model, and the undo steps are the journal's last
//! entries, newest last. A new command clears the redo stack.
//!
//! A step also carries the session's [`Document`] (its file and the revision saved there) when
//! its command changed which document the session is, as `geometry.open` with `"model": "new"`
//! does: undo makes the previous file current again, redo the new untitled model. Other steps
//! leave the document alone, so saving between edits and then undoing them keeps the file.
//!
//! History is bounded by step count ([`MAX_UNDO_STEPS`]) and by an estimate of the memory the
//! kept states hold ([`DEFAULT_UNDO_MEMORY`], [`Session::set_undo_memory`]): when either is
//! exceeded, the oldest undo steps go first, then the redo steps farthest from the current state.
//! Designs and surfaces are shared ([`Arc`]), so a step only pays for those it alone keeps alive.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

use fieldcraft_geometry::Design;
use fieldcraft_geometry::tagged_mesh::TaggedSurface;
use fieldcraft_model::{Model, ReactionTarget};
use serde_json::{Value, json};

use crate::{EngineError, Result, Session};

/// Most undo steps kept.
pub const MAX_UNDO_STEPS: usize = 500;

/// Memory the undo and redo steps may hold by default (estimated).
pub const DEFAULT_UNDO_MEMORY: usize = 1 << 30;

/// Estimated bytes of one node (label, coordinates, map entry overhead).
const NODE_BYTES: usize = 64;
/// Estimated bytes of one element without its node list.
const ELEMENT_BYTES: usize = 72;
const TAGGED_ELEMENT_BYTES: usize = 160;
const TAGGED_NODE_BYTES: usize = 32;
const DEFINITION_BYTES: usize = 512;
/// A rebuilt design's B-rep is not measurable through its API; each design a step alone keeps
/// alive counts as this much.
const DESIGN_BYTES: usize = 16 << 20;

/// What an undo step restores.
#[derive(Debug, Clone, Default)]
pub(crate) struct State {
    model: Model,
    design: Option<Arc<Design>>,
    surfaces: Vec<Arc<TaggedSurface>>,
    sources: fieldcraft_io::Geometry,
    revision: u64,
    /// The document before the step, when the step changed it.
    pub(crate) document: Option<Document>,
}

impl State {
    pub(crate) fn model(&self) -> &Model {
        &self.model
    }

    pub(crate) fn design(&self) -> &Option<Arc<Design>> {
        &self.design
    }

    pub(crate) fn surfaces(&self) -> &[Arc<TaggedSurface>] {
        &self.surfaces
    }

    pub(crate) fn sources(&self) -> &fieldcraft_io::Geometry {
        &self.sources
    }
}

/// The reaction targets after a number of journalled commands, wherever they changed, oldest first.
pub(crate) type TargetHistory = Vec<(usize, BTreeMap<String, ReactionTarget>)>;

/// Which document the session is: the model file it belongs to and the revision saved
/// there ([`Session::is_dirty`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Document {
    pub(crate) path: Option<String>,
    pub(crate) saved_revision: Option<u64>,
    pub(crate) migrated_from: Option<u32>,
    /// The sample it was opened as, which names it until it is saved ([`Session::sample`]).
    pub(crate) sample: Option<&'static str>,
    external: Option<Arc<fieldcraft_io::external::Series>>,
    external_view: Option<crate::external_view::ExternalView>,
    saved_external_view: Option<crate::external_view::ExternalView>,
    external_generation: u64,
    saved_external_generation: u64,
}

impl Document {
    /// Compare file identity without scanning the frame arrays shared by the snapshot.
    pub(crate) fn matches(&self, session: &Session) -> bool {
        self.path == session.path
            && self.saved_revision == session.saved_revision
            && self.migrated_from == session.migrated_from
            && self.sample == session.sample
            && self.external_generation == session.external_generation
    }
}

#[derive(Debug, Clone)]
struct UndoStep {
    /// The state before the journal's matching entry ran.
    state: State,
    bytes: usize,
}

#[derive(Debug, Clone)]
struct RedoStep {
    /// The state the entry led to.
    state: State,
    entry: (String, Value),
    bytes: usize,
}

#[derive(Debug, Clone)]
struct ExternalState {
    external: Option<Arc<fieldcraft_io::external::Series>>,
    external_view: Option<crate::external_view::ExternalView>,
    saved_external_view: Option<crate::external_view::ExternalView>,
    external_generation: u64,
    saved_external_generation: u64,
}

#[derive(Debug, Clone)]
struct EditSnapshot {
    after_revision: u64,
    state: State,
    journal: Vec<(String, Value)>,
    journal_header: fieldcraft_io::JournalHeader,
    non_journalled_base: bool,
    edit_index: usize,
    undo_len: usize,
    redo_entries: Vec<(String, Value)>,
    /// The reaction targets of `journal` and `redo_entries` ([`Session::target_history`]).
    targets: TargetHistory,
    external: Option<ExternalState>,
    /// The session's external-results generation when the snapshot's edit is current; results
    /// imported afterwards are newer than `external` and stay when the edit is undone or redone.
    after_external_generation: u64,
    bytes: usize,
}

#[derive(Debug, Clone)]
pub(crate) struct History {
    undo: VecDeque<UndoStep>,
    redo: Vec<RedoStep>,
    edit_undo: Vec<EditSnapshot>,
    edit_redo: Vec<EditSnapshot>,
    /// Estimated bytes held by all stacks.
    bytes: usize,
    limit: usize,
    record: bool,
}

impl Default for History {
    fn default() -> Self {
        History {
            undo: VecDeque::new(),
            redo: Vec::new(),
            edit_undo: Vec::new(),
            edit_redo: Vec::new(),
            bytes: 0,
            limit: DEFAULT_UNDO_MEMORY,
            record: true,
        }
    }
}

impl History {
    fn push_undo_untrimmed(&mut self, step: UndoStep) {
        self.bytes = self.bytes.saturating_add(step.bytes);
        self.undo.push_back(step);
    }

    fn push_undo(&mut self, step: UndoStep, current_revision: u64) {
        self.push_undo_untrimmed(step);
        self.trim(current_revision);
    }

    fn pop_undo(&mut self) -> Option<UndoStep> {
        let step = self.undo.pop_back()?;
        self.bytes = self.bytes.saturating_sub(step.bytes);
        Some(step)
    }

    fn pop_redo(&mut self) -> Option<RedoStep> {
        let step = self.redo.pop()?;
        self.bytes = self.bytes.saturating_sub(step.bytes);
        Some(step)
    }

    fn push_redo_untrimmed(&mut self, step: RedoStep) {
        self.bytes = self.bytes.saturating_add(step.bytes);
        self.redo.push(step);
    }

    fn push_redo(&mut self, step: RedoStep, current_revision: u64) {
        self.push_redo_untrimmed(step);
        self.trim(current_revision);
    }

    fn clear_redo(&mut self) {
        let dropped: usize = self.redo.iter().map(|r| r.bytes).sum();
        self.bytes = self.bytes.saturating_sub(dropped);
        self.redo.clear();
    }

    fn clear_edit_redo(&mut self) {
        let dropped: usize = self.edit_redo.iter().map(|r| r.bytes).sum();
        self.bytes = self.bytes.saturating_sub(dropped);
        self.edit_redo.clear();
    }

    fn recompute_bytes(&mut self) {
        let undo: usize = self.undo.iter().map(|s| s.bytes).sum();
        let redo: usize = self.redo.iter().map(|s| s.bytes).sum();
        let edit_undo: usize = self.edit_undo.iter().map(|s| s.bytes).sum();
        let edit_redo: usize = self.edit_redo.iter().map(|s| s.bytes).sum();
        self.bytes = undo.saturating_add(redo).saturating_add(edit_undo).saturating_add(edit_redo);
    }

    fn prune_unreachable_edits(&mut self, current_revision: u64) {
        let mut reachable: BTreeSet<u64> = BTreeSet::new();
        reachable.insert(current_revision);
        for u in &self.undo {
            reachable.insert(u.state.revision);
        }
        for r in &self.redo {
            reachable.insert(r.state.revision);
        }
        let mut redo_reachable = reachable.clone();
        let mut keep_undo = vec![false; self.edit_undo.len()];
        for (idx, snap) in self.edit_undo.iter().enumerate().rev() {
            if reachable.contains(&snap.after_revision) {
                keep_undo[idx] = true;
                reachable.insert(snap.state.revision);
            }
        }
        let mut keep_iter = keep_undo.into_iter();
        self.edit_undo.retain(|_| keep_iter.next().unwrap_or(false));

        let mut keep_redo = vec![false; self.edit_redo.len()];
        for (idx, snap) in self.edit_redo.iter().enumerate().rev() {
            if redo_reachable.contains(&snap.after_revision) {
                keep_redo[idx] = true;
                redo_reachable.insert(snap.state.revision);
            }
        }
        let mut keep_redo_iter = keep_redo.into_iter();
        self.edit_redo.retain(|_| keep_redo_iter.next().unwrap_or(false));
        self.recompute_bytes();
    }

    /// Drop excess steps and evict edit redo, non-tip edit snapshots, oldest undo, farthest redo,
    /// and finally tip edit snapshots until within the memory limit.
    fn trim(&mut self, current_revision: u64) {
        while self.undo.len() > MAX_UNDO_STEPS {
            if let Some(old) = self.undo.pop_front() {
                self.bytes = self.bytes.saturating_sub(old.bytes);
            }
        }
        while self.edit_undo.len() > MAX_UNDO_STEPS {
            let old = self.edit_undo.remove(0);
            self.bytes = self.bytes.saturating_sub(old.bytes);
        }
        while self.edit_redo.len() > MAX_UNDO_STEPS {
            let old = self.edit_redo.remove(0);
            self.bytes = self.bytes.saturating_sub(old.bytes);
        }
        self.edit_redo.retain(|e| e.bytes <= self.limit);
        self.edit_undo.retain(|e| e.bytes <= self.limit);
        self.prune_unreachable_edits(current_revision);
        while self.bytes > self.limit {
            if !self.edit_redo.is_empty() {
                let old = self.edit_redo.remove(0);
                self.bytes = self.bytes.saturating_sub(old.bytes);
            } else if !self.edit_undo.is_empty()
                && (self.undo.is_empty() || self.edit_undo.first().is_some_and(|e| e.after_revision != current_revision))
            {
                let old = self.edit_undo.remove(0);
                self.bytes = self.bytes.saturating_sub(old.bytes);
            } else if let Some(old) = self.undo.pop_front() {
                self.bytes = self.bytes.saturating_sub(old.bytes);
                self.prune_unreachable_edits(current_revision);
            } else if !self.redo.is_empty() {
                let old = self.redo.remove(0);
                self.bytes = self.bytes.saturating_sub(old.bytes);
                self.prune_unreachable_edits(current_revision);
            } else if !self.edit_undo.is_empty() {
                let old = self.edit_undo.remove(0);
                self.bytes = self.bytes.saturating_sub(old.bytes);
            } else {
                break;
            }
        }
    }
}

fn json_bytes(v: &Value) -> usize {
    match v {
        Value::Null | Value::Bool(_) | Value::Number(_) => std::mem::size_of::<Value>(),
        Value::String(s) => std::mem::size_of::<Value>().saturating_add(s.capacity()),
        Value::Array(a) => a.iter().fold(std::mem::size_of::<Value>(), |acc, item| acc.saturating_add(json_bytes(item))),
        Value::Object(m) => {
            m.iter().fold(std::mem::size_of::<Value>(), |acc, (k, val)| acc.saturating_add(k.capacity()).saturating_add(json_bytes(val)))
        }
    }
}

fn journal_bytes(journal: &[(String, Value)]) -> usize {
    journal.iter().fold(0usize, |acc, (cmd, params)| {
        acc.saturating_add(std::mem::size_of::<(String, Value)>()).saturating_add(cmd.capacity()).saturating_add(json_bytes(params))
    })
}

fn model_bytes(m: &Model) -> usize {
    let elements: usize = m.elements().values().map(|e| ELEMENT_BYTES + 4 * e.nodes.len()).sum();
    let c = m.classification();
    let definitions: usize = m.definition_counts().iter().map(|(_, n)| n).sum();
    m.nodes().len() * NODE_BYTES
        + elements
        + c.elements().len() * TAGGED_ELEMENT_BYTES
        + c.nodes().len() * TAGGED_NODE_BYTES
        + definitions * DEFINITION_BYTES
}

fn amplitude_bytes(state: &Model, current: &Model) -> usize {
    state
        .amplitudes()
        .iter()
        .filter_map(|(name, amp)| match amp {
            fieldcraft_model::Amplitude::Tabular { points } => {
                let shared = matches!(
                    current.amplitude(name),
                    Some(fieldcraft_model::Amplitude::Tabular { points: cur }) if points.ptr_eq(cur)
                );
                (!shared).then(|| points.storage_bytes())
            }
            _ => None,
        })
        .fold(0usize, usize::saturating_add)
}

fn surface_bytes(s: &TaggedSurface) -> usize {
    s.mesh.positions.len() * 24 + s.mesh.triangles.len() * 16
}

impl Session {
    pub(crate) fn snapshot(&self) -> State {
        State {
            model: self.model.clone(),
            design: self.design.clone(),
            surfaces: self.surfaces.clone(),
            sources: self.sources.clone(),
            revision: self.revision,
            document: None,
        }
    }

    pub(crate) fn document(&self) -> Document {
        Document {
            path: self.path.clone(),
            saved_revision: self.saved_revision,
            migrated_from: self.migrated_from,
            sample: self.sample,
            external: self.external.clone(),
            external_view: self.external_view.clone(),
            saved_external_view: self.saved_external_view.clone(),
            external_generation: self.external_generation,
            saved_external_generation: self.saved_external_generation,
        }
    }

    /// Make `document` current; returns the one it replaces.
    pub(crate) fn set_document(&mut self, document: Document) -> Document {
        Document {
            path: std::mem::replace(&mut self.path, document.path),
            saved_revision: std::mem::replace(&mut self.saved_revision, document.saved_revision),
            migrated_from: std::mem::replace(&mut self.migrated_from, document.migrated_from),
            sample: std::mem::replace(&mut self.sample, document.sample),
            external: std::mem::replace(&mut self.external, document.external),
            external_view: std::mem::replace(&mut self.external_view, document.external_view),
            saved_external_view: std::mem::replace(&mut self.saved_external_view, document.saved_external_view),
            external_generation: std::mem::replace(&mut self.external_generation, document.external_generation),
            saved_external_generation: std::mem::replace(&mut self.saved_external_generation, document.saved_external_generation),
        }
    }

    /// Make `state` current; returns the state it replaces.
    pub(crate) fn restore(&mut self, state: State) -> State {
        State {
            model: std::mem::replace(&mut self.model, state.model),
            design: std::mem::replace(&mut self.design, state.design),
            surfaces: std::mem::replace(&mut self.surfaces, state.surfaces),
            sources: std::mem::replace(&mut self.sources, state.sources),
            revision: std::mem::replace(&mut self.revision, state.revision),
            document: state.document.map(|d| self.set_document(d)),
        }
    }

    /// Whether the session's state differs from `state`.
    pub(crate) fn differs_from(&self, state: &State) -> bool {
        let shared = |a: &[Arc<TaggedSurface>], b: &[Arc<TaggedSurface>]| a.len() == b.len() && a.iter().zip(b).all(|(x, y)| Arc::ptr_eq(x, y));
        self.model != state.model
            || self.design.as_ref().map(Arc::as_ptr) != state.design.as_ref().map(Arc::as_ptr)
            || !shared(&self.surfaces, &state.surfaces)
            || self.sources != state.sources
    }

    fn external_state(&self) -> ExternalState {
        ExternalState {
            external: self.external.clone(),
            external_view: self.external_view.clone(),
            saved_external_view: self.saved_external_view.clone(),
            external_generation: self.external_generation,
            saved_external_generation: self.saved_external_generation,
        }
    }

    fn swap_external_state(&mut self, ext: ExternalState) -> ExternalState {
        ExternalState {
            external: std::mem::replace(&mut self.external, ext.external),
            external_view: std::mem::replace(&mut self.external_view, ext.external_view),
            saved_external_view: std::mem::replace(&mut self.saved_external_view, ext.saved_external_view),
            external_generation: std::mem::replace(&mut self.external_generation, ext.external_generation),
            saved_external_generation: std::mem::replace(&mut self.saved_external_generation, ext.saved_external_generation),
        }
    }

    /// Estimated memory `state` holds beyond what the current state shares with it.
    fn kept_bytes(&self, state: &State) -> usize {
        let design = match (&state.design, &self.design) {
            (Some(d), Some(current)) if Arc::ptr_eq(d, current) => 0,
            (Some(_), _) => DESIGN_BYTES,
            (None, _) => 0,
        };
        let surfaces: usize = state.surfaces.iter().filter(|s| !self.surfaces.iter().any(|c| Arc::ptr_eq(c, s))).map(|s| surface_bytes(s)).sum();
        let external = state
            .document
            .as_ref()
            .filter(|doc| doc.external_generation != self.external_generation)
            .and_then(|doc| doc.external.as_ref())
            .map_or(0, |data| data.frames.iter().map(fieldcraft_io::external::Frame::storage_bytes).sum::<usize>());
        model_bytes(&state.model)
            .saturating_add(amplitude_bytes(&state.model, &self.model))
            .saturating_add(design)
            .saturating_add(surfaces)
            .saturating_add(external)
    }

    fn edit_snapshot_bytes(
        &self,
        state: &State,
        journal: &[(String, Value)],
        redo_entries: &[(String, Value)],
        external: Option<&ExternalState>,
    ) -> usize {
        let ext_bytes = external
            .filter(|ext| ext.external_generation != self.external_generation)
            .and_then(|ext| ext.external.as_ref())
            .map_or(0, |data| data.frames.iter().map(fieldcraft_io::external::Frame::storage_bytes).sum::<usize>());
        self.kept_bytes(state).saturating_add(journal_bytes(journal)).saturating_add(journal_bytes(redo_entries)).saturating_add(ext_bytes)
    }

    pub(crate) fn undo_state_at(&self, index: usize) -> Option<State> {
        self.history.undo.get(index).map(|u| u.state.clone())
    }

    /// A journalled command ran from `before`: keep it as an undo step.
    pub(crate) fn record_undo(&mut self, before: State) {
        if !self.history.record {
            return;
        }
        let bytes = self.kept_bytes(&before);
        let rev = self.revision;
        self.history.clear_redo();
        self.history.clear_edit_redo();
        self.history.push_undo(UndoStep { state: before, bytes }, rev);
    }

    /// Commit an in-place journal edit: splice any untouched live-undo prefix onto `self`,
    /// record a lean pre-edit snapshot, and prune unreachable or excess snapshots.
    pub(crate) fn commit_edit_history(&mut self, before: &mut Session, from_start: bool, index: usize, oldest_undo: usize, replayed: usize) {
        let targets = before.target_history();
        let pre_undo_len = before.history.undo.len();
        let pre_redo_entries: Vec<(String, Value)> = before.redo_entries().cloned().collect();
        let is_last_step_no_redo = !from_start && index + 1 == before.journal.len() && before.history.redo.is_empty();
        let pre_external =
            (before.external_generation != self.external_generation || before.external_view != self.external_view).then(|| before.external_state());
        let pre_state = State {
            model: std::mem::take(&mut before.model),
            design: before.design.take(),
            surfaces: std::mem::take(&mut before.surfaces),
            sources: std::mem::take(&mut before.sources),
            revision: before.revision,
            document: None,
        };
        let pre_journal = std::mem::take(&mut before.journal);
        let pre_header = before.journal_header.clone();
        let pre_non_journalled = before.non_journalled_base;
        let prior_edit_undo = std::mem::take(&mut before.history.edit_undo);
        self.history.record = true;
        self.history.limit = before.history.limit;
        if is_last_step_no_redo {
            self.history.undo = std::mem::take(&mut before.history.undo);
        } else if !from_start && self.history.undo.len() == replayed {
            let prefix_len = index.saturating_sub(oldest_undo).min(before.history.undo.len());
            let mut combined = VecDeque::with_capacity(prefix_len + self.history.undo.len());
            combined.extend(before.history.undo.drain(..prefix_len));
            combined.append(&mut self.history.undo);
            self.history.undo = combined;
        }
        let bytes = self.edit_snapshot_bytes(&pre_state, &pre_journal, &pre_redo_entries, pre_external.as_ref());
        self.history.edit_undo = prior_edit_undo;
        self.history.edit_redo.clear();
        self.history.edit_undo.push(EditSnapshot {
            after_revision: self.revision,
            state: pre_state,
            journal: pre_journal,
            journal_header: pre_header,
            non_journalled_base: pre_non_journalled,
            edit_index: index,
            undo_len: pre_undo_len,
            redo_entries: pre_redo_entries,
            targets,
            external: pre_external,
            after_external_generation: self.external_generation,
            bytes,
        });
        self.history.recompute_bytes();
        self.history.prune_unreachable_edits(self.revision);
        self.history.trim(self.revision);
    }

    fn matching_edit_undo(&self) -> Option<usize> {
        self.history.edit_undo.iter().rposition(|e| e.after_revision == self.revision)
    }

    fn matching_edit_redo(&self) -> Option<usize> {
        self.history.edit_redo.iter().rposition(|e| e.after_revision == self.revision)
    }

    fn has_matching_edit_undo(&self) -> bool {
        self.matching_edit_undo().is_some()
    }

    fn has_matching_edit_redo(&self) -> bool {
        self.matching_edit_redo().is_some()
    }

    /// Whether `edit.undo` can undo a command or an in-place journal edit.
    pub fn can_undo(&self) -> bool {
        self.has_matching_edit_undo() || (!self.history.undo.is_empty() && !self.journal.is_empty())
    }

    /// Whether `edit.redo` can redo a command or an in-place journal edit.
    pub fn can_redo(&self) -> bool {
        self.has_matching_edit_redo() || !self.history.redo.is_empty()
    }

    #[cfg(test)]
    pub(crate) fn edit_undo_len(&self) -> usize {
        self.history.edit_undo.len()
    }

    /// Forget every undo and redo step (a new model was opened).
    pub(crate) fn clear_history(&mut self) {
        let limit = self.history.limit;
        self.history = History { limit, ..History::default() };
    }

    /// The configured undo memory limit in bytes.
    pub(crate) fn undo_limit(&self) -> usize {
        self.history.limit
    }

    /// Enable or disable recording of per-command undo steps (used by replay sessions).
    pub(crate) fn set_record_undo(&mut self, record: bool) {
        self.history.record = record;
    }

    /// Estimated bytes currently held by all undo/redo stacks.
    pub(crate) fn history_bytes(&self) -> usize {
        self.history.bytes
    }

    /// State at the end of all rolled-back redo entries, if any.
    pub(crate) fn final_redo_state(&self) -> Option<&State> {
        self.history.redo.first().map(|r| &r.state)
    }

    /// Bound the estimated memory of the undo history (bytes); older steps beyond it go.
    pub fn set_undo_memory(&mut self, bytes: usize) {
        self.history.limit = bytes;
        self.history.trim(self.revision);
    }

    /// The number of steps that can be undone and redone.
    pub fn undo_depth(&self) -> (usize, usize) {
        (self.history.undo.len(), self.history.redo.len())
    }

    /// The undone commands redo would run, the next one first.
    pub fn redo_entries(&self) -> impl Iterator<Item = &(String, Value)> {
        self.history.redo.iter().rev().map(|r| &r.entry)
    }

    /// The reaction targets as the full journal had them, its redo entries included, as far back as
    /// the undo steps go: a replay runs those commands again, those a later one undid too.
    pub(crate) fn target_history(&self) -> TargetHistory {
        let before = self.history.undo.iter().map(|u| &u.state.model);
        let after = self.history.redo.iter().rev().map(|r| &r.state.model);
        let oldest = self.journal.len().saturating_sub(self.history.undo.len());
        let mut out = TargetHistory::new();
        for (k, model) in before.chain(std::iter::once(&self.model)).chain(after).enumerate() {
            let targets = model.reaction_targets();
            if out.last().is_none_or(|(_, last)| last != targets) {
                out.push((oldest + k, targets.clone()));
            }
        }
        out
    }

    /// While a History edit runs the journal again: target `name` as the running command left it
    /// the first time (a command from before the undo steps: as the oldest of them has it).
    pub(crate) fn replayed_target(&self, name: &str) -> Option<&ReactionTarget> {
        let done = self.journal.len() + 1;
        let (_, targets) = self.replayed_targets.iter().rfind(|(k, _)| *k <= done).or(self.replayed_targets.first())?;
        targets.get(name)
    }

    /// Geometry sources at the end of the full journal (including any rolled-back redo entries).
    pub(crate) fn final_sources(&self) -> &fieldcraft_io::Geometry {
        self.history.redo.first().map_or(&self.sources, |r| &r.state.sources)
    }

    fn history_report(&self, done: &str, command: &str) -> Value {
        let (undo, redo) = self.undo_depth();
        json!({done: command, "undo": undo, "redo": redo})
    }

    /// Roll the journal marker 1-to-1 to `target` steps (within the reachable undo/redo range)
    /// without triggering edit-level undo/redo snapshots.
    pub fn roll_to(&mut self, target: usize) -> Result<Value> {
        let (undo, redo) = self.undo_depth();
        let done = self.journal.len();
        let oldest = done.saturating_sub(undo);
        if target < oldest || target > done + redo {
            return Err(EngineError::Params(format!("cannot roll to step {target} (reachable range: {oldest}..={})", done + redo)));
        }
        if target < done {
            for _ in 0..(done - target) {
                self.undo_journal_step_inner(false)?;
            }
            self.history.trim(self.revision);
            self.refresh_results();
        } else if target > done {
            for _ in 0..(target - done) {
                self.redo_journal_step_inner(false)?;
            }
            self.history.trim(self.revision);
            self.refresh_results();
        }
        let (u, r) = self.undo_depth();
        Ok(json!({"rolled_to": self.journal.len(), "undo": u, "redo": r}))
    }

    /// Undo the last journalled command or in-place journal edit.
    pub fn undo(&mut self) -> Result<Value> {
        if self.has_matching_edit_undo() {
            return self.undo_edit();
        }
        self.undo_journal_step()
    }

    /// Undo the last 1-to-1 journalled command.
    pub(crate) fn undo_journal_step(&mut self) -> Result<Value> {
        self.undo_journal_step_inner(true)
    }

    fn undo_journal_step_inner(&mut self, trim: bool) -> Result<Value> {
        if self.history.undo.is_empty() || self.journal.is_empty() {
            return Err(EngineError::Params("nothing to undo".into()));
        }
        let (Some(step), Some(entry)) = (self.history.pop_undo(), self.journal.pop()) else {
            return Err(EngineError::Params("nothing to undo".into()));
        };
        let after = self.restore(step.state);
        let bytes = self.kept_bytes(&after);
        let command = entry.0.clone();
        let rev = self.revision;
        let redo_step = RedoStep { state: after, entry, bytes };
        if trim {
            self.history.push_redo(redo_step, rev);
        } else {
            self.history.push_redo_untrimmed(redo_step);
        }
        Ok(self.history_report("undone", &command))
    }

    fn apply_edit_snapshot(&mut self, snap: EditSnapshot) -> EditSnapshot {
        let cur_targets = self.target_history();
        let cur_done = self.journal.len();
        let cur_undo_len = self.history.undo.len();
        let cur_oldest = cur_done.saturating_sub(cur_undo_len);
        let cur_redo_entries: Vec<(String, Value)> = self.redo_entries().cloned().collect();
        let mut old_undo = std::mem::take(&mut self.history.undo);
        self.history.clear_redo();

        let restore_external = self.external_generation == snap.after_external_generation;
        let prev_external = snap.external.filter(|_| restore_external).map(|ext| self.swap_external_state(ext));
        let prev_state = self.restore(snap.state);
        let prev_journal = std::mem::replace(&mut self.journal, snap.journal);
        let prev_header = std::mem::replace(&mut self.journal_header, snap.journal_header);
        let prev_non_journalled = std::mem::replace(&mut self.non_journalled_base, snap.non_journalled_base);

        let opp_bytes = self.edit_snapshot_bytes(&prev_state, &prev_journal, &cur_redo_entries, prev_external.as_ref());
        let opp = EditSnapshot {
            after_revision: self.revision,
            state: prev_state,
            journal: prev_journal,
            journal_header: prev_header,
            non_journalled_base: prev_non_journalled,
            edit_index: snap.edit_index,
            undo_len: cur_undo_len,
            redo_entries: cur_redo_entries,
            targets: cur_targets,
            external: prev_external,
            after_external_generation: self.external_generation,
            bytes: opp_bytes,
        };

        let target_done = self.journal.len();
        let target_undo_len = snap.undo_len;
        let target_oldest = target_done.saturating_sub(target_undo_len);
        if target_undo_len == 0 && snap.redo_entries.is_empty() {
            drop(old_undo);
            return opp;
        }

        // Reuse the shared prefix `0..=edit_index` (whose pre-step states are identical before
        // and after the edit) and drop the displaced tail immediately before any replay.
        let prefix_end = snap.edit_index.saturating_add(1).min(target_done).min(cur_done);
        let mut kept_prefix = if cur_oldest < prefix_end {
            let take = (prefix_end - cur_oldest).min(old_undo.len());
            let mut prefix: VecDeque<UndoStep> = old_undo.drain(..take).collect();
            if target_oldest > cur_oldest {
                let drop_front = (target_oldest - cur_oldest).min(prefix.len());
                prefix.drain(..drop_front);
            }
            prefix
        } else {
            VecDeque::new()
        };
        drop(old_undo);

        let edit_bytes: usize = self.history.edit_undo.iter().chain(&self.history.edit_redo).map(|e| e.bytes).sum();
        let opp_counted = if opp_bytes <= self.history.limit { opp_bytes } else { 0 };
        if target_undo_len > 0 {
            if prefix_end == target_done {
                self.history.undo = kept_prefix;
            } else if prefix_end == snap.edit_index.saturating_add(1)
                && let Some(anchor_state) = kept_prefix.back().map(|u| u.state.clone())
            {
                let kept_bytes: usize = kept_prefix.iter().map(|u| u.bytes).sum();
                let budget = self.history.limit.saturating_sub(kept_bytes.saturating_add(edit_bytes).saturating_add(opp_counted));
                if budget > 0
                    && let Some(entries) = self.journal.get(snap.edit_index..target_done)
                    && let Some(script) = build_replay_script(&self.journal_header, entries)
                {
                    let mut replay = crate::cmd::edit::prepare_within_history_replay(self, snap.edit_index, anchor_state, Some(budget));
                    replay.replayed_targets.clone_from(&snap.targets);
                    if let Ok(run) = replay.run_script_kept(&script, |_| ())
                        && run.failure.is_none()
                        && replay.journal.len() == target_done
                    {
                        let expected_tail = target_done.saturating_sub(snap.edit_index);
                        if replay.history.undo.len() == expected_tail {
                            kept_prefix.extend(replay.history.undo.drain(1..));
                            while kept_prefix.len() > target_undo_len {
                                kept_prefix.pop_front();
                            }
                            self.history.undo = kept_prefix;
                        } else {
                            while replay.history.undo.len() > target_undo_len {
                                replay.history.undo.pop_front();
                            }
                            self.history.undo = replay.history.undo;
                        }
                    }
                }
            } else if !self.non_journalled_base {
                let budget = self.history.limit.saturating_sub(edit_bytes.saturating_add(opp_counted));
                if budget > 0
                    && let Some(entries) = self.journal.get(..target_done)
                    && let Some(script) = build_replay_script(&self.journal_header, entries)
                    && let Ok(mut replay) = crate::cmd::edit::prepare_from_start_session(self, Some(budget))
                        .map(|r| Session { replayed_targets: snap.targets.clone(), ..r })
                    && let Ok(run) = replay.run_script_kept(&script, |_| ())
                    && run.failure.is_none()
                    && replay.journal.len() == target_done
                {
                    while replay.history.undo.len() > target_undo_len {
                        replay.history.undo.pop_front();
                    }
                    self.history.undo = replay.history.undo;
                }
            }
        }

        if !snap.redo_entries.is_empty() {
            let mut replay = crate::cmd::edit::prepare_within_history_replay(self, target_done, self.snapshot(), None);
            replay.replayed_targets = snap.targets;
            let mut steps = Vec::with_capacity(snap.redo_entries.len());
            for (cmd, params) in snap.redo_entries {
                let single = [(cmd.clone(), params.clone())];
                let Some(script) = build_replay_script(&self.journal_header, &single) else {
                    break;
                };
                let prev_doc = replay.document();
                let prev_len = replay.journal.len();
                let Ok(run) = replay.run_script_kept(&script, |_| ()) else {
                    break;
                };
                if run.failure.is_some() || replay.journal.len() == prev_len {
                    break;
                }
                let mut post_state = replay.snapshot();
                if !prev_doc.matches(&replay) {
                    post_state.document = Some(replay.document());
                }
                let bytes = self.kept_bytes(&post_state);
                steps.push(RedoStep { state: post_state, entry: (cmd, params), bytes });
            }
            steps.reverse();
            self.history.redo = steps;
        }

        opp
    }

    fn undo_edit(&mut self) -> Result<Value> {
        let pos = self.matching_edit_undo().ok_or_else(|| EngineError::Params("nothing to undo".into()))?;
        let snap = self.history.edit_undo.remove(pos);
        self.history.edit_undo.truncate(pos);
        let opp = self.apply_edit_snapshot(snap);
        self.history.edit_redo.push(opp);
        self.history.recompute_bytes();
        self.history.trim(self.revision);
        self.refresh_results();
        Ok(self.history_report("undone", "edit.journal.step"))
    }

    /// Redo the last undone command or in-place journal edit.
    pub fn redo(&mut self) -> Result<Value> {
        if self.has_matching_edit_redo() {
            return self.redo_edit();
        }
        self.redo_journal_step()
    }

    /// Redo the last 1-to-1 undone command.
    pub(crate) fn redo_journal_step(&mut self) -> Result<Value> {
        self.redo_journal_step_inner(true)
    }

    fn redo_journal_step_inner(&mut self, trim: bool) -> Result<Value> {
        let step = self.history.pop_redo().ok_or_else(|| EngineError::Params("nothing to redo".into()))?;
        let before = self.restore(step.state);
        let bytes = self.kept_bytes(&before);
        let command = step.entry.0.clone();
        self.journal.push(step.entry);
        let rev = self.revision;
        let undo_step = UndoStep { state: before, bytes };
        if trim {
            self.history.push_undo(undo_step, rev);
        } else {
            self.history.push_undo_untrimmed(undo_step);
        }
        Ok(self.history_report("redone", &command))
    }

    fn redo_edit(&mut self) -> Result<Value> {
        let pos = self.matching_edit_redo().ok_or_else(|| EngineError::Params("nothing to redo".into()))?;
        let snap = self.history.edit_redo.remove(pos);
        self.history.edit_redo.truncate(pos);
        let opp = self.apply_edit_snapshot(snap);
        self.history.edit_undo.push(opp);
        self.history.recompute_bytes();
        self.history.trim(self.revision);
        self.refresh_results();
        Ok(self.history_report("redone", "edit.journal.step"))
    }
}

fn build_replay_script(header: &fieldcraft_io::JournalHeader, entries: &[(String, Value)]) -> Option<Value> {
    let mut obj = serde_json::to_value(header).ok()?;
    let commands: Vec<Value> = entries.iter().map(|(cmd, params)| json!({"command": cmd, "params": params})).collect();
    if let Some(map) = obj.as_object_mut() {
        map.insert("commands".into(), Value::Array(commands));
    }
    Some(obj)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    fn add_node(s: &mut Session, label: u32) {
        s.execute("mesh.node.add", &json!({"label": label, "xyz": [label, 0, 0]})).unwrap();
    }

    #[test]
    fn undo_and_redo_walk_the_journal() {
        let mut s = Session::default();
        assert!(s.execute("edit.undo", &json!({})).is_err());
        assert!(s.execute("edit.redo", &json!({})).is_err());
        for label in 1..=3 {
            add_node(&mut s, label);
        }
        s.execute("model.info", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (3, 0));
        let three = (s.model.clone(), s.revision());

        let r = s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(r, json!({"undone": "mesh.node.add", "undo": 2, "redo": 1}));
        assert_eq!(s.model.nodes().len(), 2);
        assert_eq!(s.journal.len(), 2);
        s.execute("edit.undo", &json!({})).unwrap();
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.nodes().is_empty() && s.journal.is_empty());
        assert!(!s.is_dirty(), "back to the start");
        assert!(s.execute("edit.undo", &json!({})).is_err());

        for _ in 0..3 {
            s.execute("edit.redo", &json!({})).unwrap();
        }
        assert_eq!((s.model.clone(), s.revision()), three);
        assert_eq!(s.journal.len(), 3);
        assert!(s.execute("edit.redo", &json!({})).is_err());

        // A new command after an undo drops what could be redone.
        s.execute("edit.undo", &json!({})).unwrap();
        add_node(&mut s, 9);
        assert_eq!(s.undo_depth(), (3, 0));
        assert_eq!(s.journal.last().unwrap().1["label"], 9);
        // The journal replays to the current model.
        let mut replay = Session::default();
        let script: Vec<Value> = s.journal.iter().map(|(c, p)| json!({"command": c, "params": p})).collect();
        replay.run_script(&Value::Array(script)).unwrap();
        assert_eq!(replay.model, s.model);
    }

    #[test]
    fn failed_commands_and_queries_are_not_undo_steps() {
        let mut s = Session::default();
        add_node(&mut s, 1);
        assert!(s.execute("mesh.node.add", &json!({"label": 0, "xyz": [0, 0, 0]})).is_err());
        s.execute("model.check", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (1, 0));
    }

    #[test]
    fn history_is_bounded_by_steps_and_memory() {
        let mut s = Session::default();
        for label in 1..=(MAX_UNDO_STEPS as u32 + 20) {
            add_node(&mut s, label);
        }
        assert_eq!(s.undo_depth().0, MAX_UNDO_STEPS);
        // The oldest steps go; undo still works back to there and stops.
        for _ in 0..MAX_UNDO_STEPS {
            s.execute("edit.undo", &json!({})).unwrap();
        }
        assert_eq!(s.model.nodes().len(), 20);
        assert!(s.execute("edit.undo", &json!({})).is_err());
        assert_eq!(s.journal.len(), 20, "the journal keeps what can no longer be undone");

        // A memory cap keeps only the steps that fit.
        let mut s = Session::default();
        s.set_undo_memory(40 * NODE_BYTES);
        for label in 1..=20 {
            add_node(&mut s, label);
        }
        // The steps before the 20th and 19th node hold 19 and 18 nodes.
        assert_eq!(s.undo_depth(), (2, 0));
        assert!(s.history.bytes <= 40 * NODE_BYTES);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.undo_depth(), (1, 1), "the redo step fits too");
        s.set_undo_memory(0);
        assert_eq!(s.undo_depth(), (0, 0));
        assert_eq!(s.history.bytes, 0);
    }

    #[test]
    fn amplitude_points_are_shared_in_undo_and_counted_when_unshared() {
        let mut s = Session::default();
        let pts: Vec<Value> = (0..5_000).map(|i| json!({"time": f64::from(i), "value": 1.0})).collect();
        s.execute("model.amplitude.create", &json!({"name": "Long", "type": "tabular", "points": pts})).unwrap();
        let after_create = s.history.bytes;
        // Unrelated edits share the Arc point buffer with the current model (`kept_bytes` adds 0 point bytes).
        add_node(&mut s, 1);
        let fieldcraft_model::Amplitude::Tabular { points: live_pts } = s.model.amplitude("Long").unwrap() else {
            panic!("expected tabular amplitude");
        };
        let fieldcraft_model::Amplitude::Tabular { points: snap_pts } = s.history.undo.back().unwrap().state.model.amplitude("Long").unwrap() else {
            panic!("expected tabular amplitude in snapshot");
        };
        assert!(live_pts.ptr_eq(snap_pts), "undo snapshot shares amplitude points by Arc");
        let delta = s.history.bytes.saturating_sub(after_create);
        assert!(delta < 4096, "shared curve costs 0 point bytes in kept_bytes (delta {delta})");

        // Deleting the amplitude makes the prior snapshot hold the unshared 5,000 * 16 = 80,000 bytes.
        s.execute("model.amplitude.delete", &json!({"name": "Long"})).unwrap();
        assert!(s.history.bytes >= 80_000, "unshared curve bytes counted after deletion: {}", s.history.bytes);
    }
}
