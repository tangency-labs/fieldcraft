//! The results layout on the Zarr v3 store: the root index (the store root's `zarr.json`), one group per
//! step, and the arrays of a step (fields, entity lists, supports, tables, ragged rows, text). Every size
//! read from disk is capped before it is allocated; every document is canonical.

pub mod frames;
pub mod kinds;
pub mod step;

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::store::{Key, ReadStore, WriteStore};
use crate::zarr::codec::Compressor;
use crate::zarr::meta::{MAX_META_BYTES, group_attributes, group_bytes};
use crate::{Error, Result, model_error, sha256_hex};

pub use frames::{FrameData, FrameSetWriter};
pub use step::{Role, StepReader, StepWriter};

/// The layout version the root index records.
pub const STORE_VERSION: u32 = 1;
/// The most a packed results part may decode to per byte it holds: deflate's largest compression ratio, 1032:1
/// (RFC 1951: a 258-byte match coded in 2 bits).
pub const DEFLATE_MAX_RATIO: u64 = 1032;

/// Bytes a read of one results store may decode, the fill of missing chunks included. Shared by every array read of
/// that store, so a file cannot decode more than its budget however its arrays declare their shapes.
#[derive(Debug)]
pub struct ReadBudget {
    total: u64,
    left: std::cell::Cell<u64>,
}

impl ReadBudget {
    pub fn new(bytes: u64) -> ReadBudget {
        ReadBudget { total: bytes, left: std::cell::Cell::new(bytes) }
    }

    /// Takes `bytes` from the budget; `Error::Limit` when fewer remain, and then nothing is taken.
    pub fn spend(&self, bytes: u64) -> Result<()> {
        match self.left.get().checked_sub(bytes) {
            Some(left) => {
                self.left.set(left);
                Ok(())
            }
            None => Err(Error::Limit(format!("the results would decode to more than {} bytes", self.total))),
        }
    }
}
/// Rows per chunk along an entity axis (P0: within 0.3 % of the best ratio, fastest parallel frame decode).
pub const ENTITY_CHUNK: u64 = 1 << 18;
/// Lattice cells per chunk per axis.
pub const GRID_CHUNK: u64 = 64;
/// Bytes a frame chunk aims at (P4b): frames per chunk = max(1, FRAME_CHUNK_BYTES / one frame's bytes per chunk).
pub const FRAME_CHUNK_BYTES: u64 = 1 << 22;
/// Rows per chunk of a table column, a ragged array or a history.
pub const TABLE_CHUNK: u64 = 1 << 16;
/// Most frames in one frame set.
pub const MAX_FRAMES: u64 = 1_000_000;
/// Most arrays under one step.
pub const MAX_ARRAYS: usize = 4096;
/// Most components of a field or a column: a 4×4 complex tensor; with ENTITY_CHUNK rows a chunk stays within MAX_CHUNK_BYTES.
pub const MAX_COMPONENTS: usize = 16;

/// Where a step stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum State {
    Complete,
    Partial,
    Running,
}

/// One step in the root index.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StepEntry {
    pub id: String,
    pub kind: String,
    pub schema: u32,
    pub definition: String,
    pub state: State,
}

/// The root index: the store root's `zarr.json`, attributes
/// {"fieldcraft": {"results": 1, "generator": …, "steps": {name: StepEntry}, "running": {name: StepEntry}}}.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Root {
    pub generator: String,
    pub steps: BTreeMap<String, StepEntry>,
    pub running: BTreeMap<String, StepEntry>,
}

impl Root {
    /// `None` when the store has no root `zarr.json`.
    pub fn read<S: ReadStore + ?Sized>(store: &S) -> Result<Option<Root>> {
        let key = Key::new("zarr.json")?;
        let Some(bytes) = store.get(&key, MAX_META_BYTES)? else {
            return Ok(None);
        };
        let attributes = group_attributes(&bytes)?;
        let fc = attributes
            .get("fieldcraft")
            .and_then(Value::as_object)
            .ok_or_else(|| Error::Invalid("the root index has no fieldcraft attributes".into()))?;
        let generator =
            fc.get("generator").and_then(Value::as_str).ok_or_else(|| Error::Invalid("the root index has no generator".into()))?.to_string();
        let results = fc.get("results").and_then(Value::as_u64).ok_or_else(|| Error::Invalid("the root index has no results version".into()))?;
        if results > u64::from(STORE_VERSION) {
            return Err(Error::Version(format!(
                "these results were written by {generator} (results {results}); this FieldCraft reads results up to {STORE_VERSION}"
            )));
        }
        if results != u64::from(STORE_VERSION) {
            return Err(Error::Invalid(format!("results version {results} is not {STORE_VERSION}")));
        }
        let root = Root { generator, steps: entries(fc.get("steps"))?, running: entries(fc.get("running"))? };
        check_entries(&root.steps, step_id)?;
        check_entries(&root.running, step_id)?;
        Ok(Some(root))
    }

    /// One atomic `set` of the root `zarr.json`. A root whose document would exceed MAX_META_BYTES is `Error::Limit`.
    pub fn write<S: WriteStore + ?Sized>(&self, store: &mut S) -> Result<()> {
        check_entries(&self.steps, step_id)?;
        check_entries(&self.running, step_id)?;
        let attributes = json!({"fieldcraft": {
            "results": STORE_VERSION,
            "generator": self.generator,
            "steps": self.steps,
            "running": self.running,
        }});
        let bytes = group_bytes(&attributes)?;
        if bytes.len() as u64 > MAX_META_BYTES {
            return Err(Error::Limit(format!("the root index is {} bytes (at most {MAX_META_BYTES})", bytes.len())));
        }
        store.set(&Key::new("zarr.json")?, &bytes)
    }
}

/// The steps of one map of the root index: absent is empty; each entry parses, under the caps.
fn entries(value: Option<&Value>) -> Result<BTreeMap<String, StepEntry>> {
    let Some(value) = value else {
        return Ok(BTreeMap::new());
    };
    let object = value.as_object().ok_or_else(|| Error::Invalid("the root index's steps are an object".into()))?;
    if object.len() > crate::results::MAX_STEPS {
        return Err(Error::Limit(format!("the root index lists more than {} steps", crate::results::MAX_STEPS)));
    }
    object
        .iter()
        .map(|(name, entry)| {
            let parsed =
                serde_json::from_value::<StepEntry>(entry.clone()).map_err(|e| Error::Invalid(format!("step `{name}` of the root index: {e}")))?;
            Ok((name.clone(), parsed))
        })
        .collect()
}

/// Each name is a valid step name, each id is `id_of(name)`, no two names share an id, and each
/// definition is 64 lower-case hex digits. `id_of` is [`step_id`]; a test passes a colliding one, since
/// a real collision of 64 bits cannot be built.
fn check_entries(map: &BTreeMap<String, StepEntry>, id_of: fn(&str) -> String) -> Result<()> {
    if map.len() > crate::results::MAX_STEPS {
        return Err(Error::Limit(format!("the root index lists more than {} steps", crate::results::MAX_STEPS)));
    }
    let mut by_id: BTreeMap<&str, &str> = BTreeMap::new();
    for (name, entry) in map {
        fieldcraft_model::check_name("step", name).map_err(|e| model_error("results", e))?;
        let expected = id_of(name);
        if entry.id != expected {
            return Err(Error::Invalid(format!("step `{name}` has id `{}`, not `{expected}`", entry.id)));
        }
        if let Some(other) = by_id.insert(entry.id.as_str(), name.as_str()) {
            return Err(Error::Invalid(format!("steps `{other}` and `{name}` share the id `{}`", entry.id)));
        }
        let hex = entry.definition.len() == 64 && entry.definition.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c));
        if !hex {
            return Err(Error::Invalid(format!("step `{name}` has a definition that is not 64 lower-case hex digits")));
        }
    }
    Ok(())
}

/// "s-" + the first 16 characters of the SHA-256 of the step name.
pub fn step_id(step: &str) -> String {
    let digest: String = sha256_hex(step.as_bytes()).chars().take(16).collect();
    format!("s-{digest}")
}

/// How a field is stored (DESIGN §5 "Precision").
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Encoding {
    pub single: bool,
    pub keepbits: Option<u8>,
    pub compressor: Compressor,
    pub shuffle: bool,
}

impl Encoding {
    /// The default: the solver's precision, byte shuffle, gzip level 6.
    pub const LOSSLESS: Encoding = Encoding { single: false, keepbits: None, compressor: Compressor::Gzip { level: 6 }, shuffle: true };
    /// Uncompressed and exact: arrays a third-party reader maps directly.
    pub const EXACT_RAW: Encoding = Encoding { single: false, keepbits: None, compressor: Compressor::None, shuffle: false };

    /// Whether the stored values differ from the solved ones.
    pub fn is_lossy(&self) -> bool {
        self.single || self.keepbits.is_some()
    }
}

/// `Invalid` unless `quantity` is the serde name of a [`fieldcraft_model::units::Quantity`]: the name a reader
/// converts the field's values with at the display boundary.
pub(crate) fn check_quantity(quantity: &str) -> Result<()> {
    serde_json::from_value::<fieldcraft_model::units::Quantity>(json!(quantity))
        .map(|_| ())
        .map_err(|_| Error::Invalid(format!("`{quantity}` is not a quantity")))
}

/// The arrays a step holds so far, shared by its `StepWriter` and its frame sets, so the writer refuses a step
/// exactly where the reader would (MAX_ARRAYS).
pub(crate) type ArrayCount = std::sync::Arc<std::sync::atomic::AtomicUsize>;

/// `Error::Limit` unless the step has room for `n` more arrays under MAX_ARRAYS.
pub(crate) fn room_for(count: &ArrayCount, n: usize) -> Result<()> {
    let held = count.load(std::sync::atomic::Ordering::Relaxed);
    if held.checked_add(n).is_none_or(|total| total > MAX_ARRAYS) {
        return Err(Error::Limit(format!("a step holds at most {MAX_ARRAYS} arrays")));
    }
    Ok(())
}

/// Counts `n` arrays just written.
pub(crate) fn add_arrays(count: &ArrayCount, n: usize) {
    count.fetch_add(n, std::sync::atomic::Ordering::Relaxed);
}

/// The keys a step's group reserves: a member may not take one of them as its path.
pub(crate) const RESERVED: [&str; 4] = ["supports", "tables", "state", "zarr.json"];

/// Attributes document `{"fieldcraft": …}` of an array or group.
pub(crate) fn fieldcraft_attributes(members: Vec<(&str, Value)>) -> Value {
    let map: serde_json::Map<String, Value> = members.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
    json!({"fieldcraft": map})
}

/// The `fieldcraft` object of an array's attributes, or `Error::Invalid` naming the array.
pub(crate) fn array_attributes<'a>(attributes: &'a Value, name: &str) -> Result<&'a serde_json::Map<String, Value>> {
    attributes.get("fieldcraft").and_then(Value::as_object).ok_or_else(|| Error::Invalid(format!("array `{name}` has no fieldcraft attributes")))
}

/// Keys that a `BTreeMap` of member paths holds under `prefix/`.
pub(crate) fn under<'a, V>(set: &'a BTreeMap<String, V>, prefix: &str) -> impl Iterator<Item = &'a String> {
    let folder = format!("{prefix}/");
    set.range(folder.clone()..).take_while(move |(key, _)| key.starts_with(folder.as_str())).map(|(key, _)| key)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two step names whose ids collide are refused, naming both.
    #[test]
    fn two_names_with_one_id_are_refused() {
        let collide = |_: &str| "s-0000000000000000".to_string();
        let entry = |id: &str| StepEntry { id: id.into(), kind: "static".into(), schema: 1, definition: "0".repeat(64), state: State::Complete };
        let map: BTreeMap<String, StepEntry> =
            [("Load", entry("s-0000000000000000")), ("Pull", entry("s-0000000000000000"))].into_iter().map(|(n, e)| (n.to_string(), e)).collect();
        match check_entries(&map, collide) {
            Err(Error::Invalid(message)) => assert!(message.contains("Load") && message.contains("Pull"), "{message}"),
            other => panic!("expected a refusal naming both steps, got {other:?}"),
        }
        let alone: BTreeMap<String, StepEntry> = map.into_iter().take(1).collect();
        assert!(check_entries(&alone, collide).is_ok());
    }
}
