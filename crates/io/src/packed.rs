//! The results of a format 7 `.fieldcraft`: a results store packed under `results/`, one ZIP entry per store key,
//! and the manifest's aggregate over those entries ([`pack_digest`]). Each step is written through its kind's
//! mapping and read back through it; once the entries match the manifest, a step that does not read is dropped with a note and the model opens.

use std::collections::BTreeMap;

use fieldcraft_model::{Model, Procedure};

use crate::results::{MAX_BYTES, MAX_STEPS, SolvedRef, Stored, StoredRef};
use crate::rstore::kinds::{explicit, kind_of, read_solved_noting, write_solved};
use crate::rstore::{DEFLATE_MAX_RATIO, Encoding, ReadBudget, Root, State, StepEntry, step_id};
use crate::store::{Key, MemoryStore, PackDigest, ZipStore, pack_digest, pack_digest_borrowed};
use crate::{Error, Result, hex, invalid};

/// The manifest's part name for the packed results: the ZIP entries `results/<key>` are its contents.
pub const PART: &str = "results/";

/// Length of a definition hash in hexadecimal.
const DEFINITION_HEX: usize = 64;

/// Most array paths a note lists for one step; the rest are counted.
const MAX_LISTED_ARRAYS: usize = 20;

/// The packed entries of `results` (step name, result; names unique) of `model`, in key order, with the aggregate the
/// manifest lists. Each entry's name is [`PART`] followed by its store key.
pub fn pack(model: &Model, results: &[(&str, StoredRef<'_>)]) -> Result<(Vec<(String, Vec<u8>)>, PackDigest)> {
    if results.len() > MAX_STEPS {
        return Err(Error::Limit(format!("{PART}: at most {MAX_STEPS} steps' results")));
    }
    let mut sorted: Vec<&(&str, StoredRef<'_>)> = results.iter().collect();
    sorted.sort_by(|a, b| a.0.cmp(b.0));
    let mut store = MemoryStore::new(MAX_BYTES);
    let mut root = Root { generator: format!("FieldCraft {}", env!("CARGO_PKG_VERSION")), ..Root::default() };
    for (name, stored) in sorted {
        if root.steps.contains_key(*name) {
            return invalid(format!("{PART}: a step's result is listed twice"));
        }
        if stored.result.step() != *name {
            return invalid(format!("{PART}: the result of step `{name}` is step `{}`'s", stored.result.step()));
        }
        let id = step_id(name);
        let kind = result_kind(model, name, stored.result);
        let written = write_solved(&mut store, Key::new(&id)?, stored.result, kind, Encoding::LOSSLESS).map_err(|e| of_step(name, e))?;
        let entry =
            StepEntry { id, kind: written.kind.to_string(), schema: written.schema, definition: hex(&stored.definition), state: State::Complete };
        root.steps.insert(name.to_string(), entry);
    }
    root.write(&mut store)?;
    let entries = store.into_sorted();
    let digest = pack_digest(&entries)?;
    Ok((entries.into_iter().map(|(key, value)| (format!("{PART}{key}"), value)).collect(), digest))
}

/// `e`, naming the step whose result it refuses.
fn of_step(name: &str, e: Error) -> Error {
    let named = |m: String| format!("{PART}: the result of step `{name}`: {m}");
    match e {
        Error::Invalid(m) => Error::Invalid(named(m)),
        Error::Version(m) => Error::Version(named(m)),
        Error::Limit(m) => Error::Limit(named(m)),
        Error::Io(m) => Error::Io(named(m)),
        Error::Refused(m) => Error::Refused(named(m)),
    }
}

/// The kind a step's result is written as: [`kind_of`] its type, except an explicit-dynamics result of a step the
/// model solves by the implicit dynamic procedure. A step the model no longer has takes [`kind_of`].
fn result_kind(model: &Model, name: &str, result: SolvedRef<'_>) -> &'static str {
    let implicit = model.step(name).is_some_and(|s| matches!(s.procedure, Procedure::ImplicitDynamic(_)));
    match result {
        SolvedRef::Explicit(_) if implicit => explicit::IMPLICIT_DYNAMIC,
        other => kind_of(other),
    }
}

/// The definition hash `text` holds (64 lower-case hex digits, checked by [`Root::read`]).
fn definition_of(text: &str) -> Result<[u8; 32]> {
    let mut out = [0u8; 32];
    for (i, byte) in out.iter_mut().enumerate() {
        let pair = text.get(2 * i..2 * i + 2).ok_or_else(|| Error::Invalid(format!("a definition of {DEFINITION_HEX} hex digits is expected")))?;
        *byte = u8::from_str_radix(pair, 16).map_err(|_| Error::Invalid("a definition is not hexadecimal".into()))?;
    }
    Ok(out)
}

/// The results of the packed entries of `file` named `names` (each [`PART`] followed by a store key), checked against
/// `expected`, the manifest's aggregate. Returns the results that read, and a note for each step that was dropped.
pub fn unpack(file: &[u8], expected: &PackDigest) -> Result<(Vec<Stored>, Vec<String>)> {
    let store = ZipStore::new(file, PART)?;
    // Key order, whatever order the ZIP lists the entries in: a re-zip that reorders them is not damage.
    let digest = pack_digest_borrowed(store.entries())?;
    if digest != *expected {
        return invalid(format!("part `{PART}` is damaged: its entries do not match the manifest's count, size or SHA-256"));
    }
    // The aggregate matched: the bytes are the ones written. From here a step that does not read (a newer store or
    // schema, a kind or codec this FieldCraft does not know) costs that step's results, never the model.
    let root = match Root::read(&store) {
        Ok(Some(root)) => root,
        Ok(None) => return Ok((Vec::new(), Vec::new())),
        Err(e) => return Ok((Vec::new(), vec![format!("the model opens without its results: {e}")])),
    };
    // Every step of the file shares one budget: the most its entries can decode to.
    let budget = ReadBudget::new(MAX_BYTES.min(DEFLATE_MAX_RATIO.saturating_mul(expected.bytes)));
    let mut results = BTreeMap::new();
    let mut notes = Vec::new();
    for name in root.running.keys() {
        notes.push(format!("step `{name}` opens without its results: it was still running"));
    }
    for (name, entry) in &root.steps {
        match read_step(&store, name, entry, &budget) {
            Ok((stored, unread)) => {
                results.insert(name.clone(), stored);
                notes.extend(unread_note(name, &unread));
            }
            Err(e) => notes.push(format!("step `{name}` opens without its results: {e}")),
        }
    }
    Ok((results.into_values().collect(), notes))
}

/// One complete step of the root index, read through its kind's mapping and checked to be that step's result, with
/// the arrays of the step that no reader of its kind asked for.
fn read_step(store: &ZipStore<'_>, name: &str, entry: &StepEntry, budget: &ReadBudget) -> Result<(Stored, Vec<String>)> {
    if entry.state != State::Complete {
        return invalid(format!("it is {:?}, and only complete steps are kept", entry.state));
    }
    let definition = definition_of(&entry.definition)?;
    let (result, unread) = read_solved_noting(store, Key::new(&entry.id)?, &entry.kind, entry.schema, budget)?;
    if result.step() != name {
        return invalid(format!("it holds the result of step `{}`", result.step()));
    }
    Ok((Stored { definition, result }, unread))
}

/// The note naming a step's arrays that no reader asked for, at most [`MAX_LISTED_ARRAYS`] of them; `None` for none.
fn unread_note(name: &str, unread: &[String]) -> Option<String> {
    if unread.is_empty() {
        return None;
    }
    let mut listed = unread.iter().take(MAX_LISTED_ARRAYS).map(String::as_str).collect::<Vec<&str>>().join(", ");
    if unread.len() > MAX_LISTED_ARRAYS {
        listed.push_str(&format!(", and {} more", unread.len() - MAX_LISTED_ARRAYS));
    }
    Some(format!("step `{name}` has arrays this FieldCraft does not read: {listed}"))
}
