//! The results store: a map from key to bytes.
//!
//! A store holds values under [`Key`]s, `/`-joined segments of `a-z 0-9 _ . -`. [`ReadStore`] reads
//! and [`WriteStore`] also writes, atomically per value. Four implementations: [`MemoryStore`]
//! (every platform), [`ZipStore`] (the stored entries of a `.fieldcraft` ZIP under a prefix, read in
//! place), [`pack_digest`] (the digest of a packed entry list) and `DirStore` (a folder beside the
//! model; native builds only).

#[cfg(not(target_arch = "wasm32"))]
pub mod dir;
pub mod memory;
pub mod pack;
pub mod zip;

#[cfg(not(target_arch = "wasm32"))]
pub use dir::DirStore;
pub use memory::MemoryStore;
pub use pack::{PackDigest, pack_digest, pack_digest_borrowed};
pub use zip::ZipStore;

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use crate::{Error, Result};

/// Longest key, in bytes.
pub const MAX_KEY_LEN: usize = 255;

/// Most keys a listing returns, and most entries an erase or a ZIP index holds.
pub const MAX_LISTED: usize = 1_000_000;

/// Characters of an invalid key shown in its error.
const KEY_SHOWN_CHARS: usize = 80;

/// A store key: `/`-joined segments of `[a-z0-9_.-]`, at most [`MAX_KEY_LEN`] bytes. No segment is
/// empty, starts with `.` (a folder store's temporary files do) or ends with it, or is a Windows device
/// name.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Key(String);

impl Key {
    /// The key `s`, or `Error::Invalid` naming it (control characters removed, cut short).
    pub fn new(s: &str) -> Result<Key> {
        if s.len() <= MAX_KEY_LEN && s.split('/').all(valid_segment) {
            Ok(Key(s.to_string()))
        } else {
            let shown: String = s.chars().filter(|c| !c.is_control()).take(KEY_SHOWN_CHARS).collect();
            Err(Error::Invalid(format!("invalid store key `{shown}`")))
        }
    }

    /// This key followed by `/` and `segment`, which may itself hold `/`.
    pub fn join(&self, segment: &str) -> Result<Key> {
        Key::new(&format!("{}/{segment}", self.0))
    }

    pub fn as_str(&self) -> &str {
        &self.0
    }
}

/// Names Windows keeps for devices, with or without an extension (`nul`, `con.json`): a folder store
/// on Windows cannot hold them as files.
const WINDOWS_DEVICES: [&str; 22] = [
    "con", "prn", "aux", "nul", "com1", "com2", "com3", "com4", "com5", "com6", "com7", "com8", "com9", "lpt1", "lpt2", "lpt3", "lpt4", "lpt5",
    "lpt6", "lpt7", "lpt8", "lpt9",
];

/// A segment of `a-z 0-9 _ . -`, neither starting nor ending with `.` (Windows drops a trailing dot),
/// and not a Windows device name.
fn valid_segment(segment: &str) -> bool {
    let stem = segment.split('.').next().unwrap_or(segment);
    segment.as_bytes().first().is_some_and(|&c| c != b'.')
        && !segment.ends_with('.')
        && !WINDOWS_DEVICES.contains(&stem)
        && segment.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'_' | b'.' | b'-'))
}

/// Reads values. A value is a byte string; a key with no value is absent.
pub trait ReadStore {
    /// The value, or `None` when absent. A value longer than `max` is `Error::Limit`.
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>>;
    /// `len` bytes from `offset`; `None` when absent; `Error::Invalid` when the value is shorter than
    /// `offset + len`.
    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>>;
    /// The value's length, `None` when absent.
    fn len(&self, key: &Key) -> Result<Option<u64>>;
    /// The direct children of `prefix` (`None`: the root): names of values and of folders (prefixes of
    /// longer keys), each once, sorted, at most [`MAX_LISTED`] (more is `Error::Limit`).
    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>>;
}

/// Reads and writes values.
pub trait WriteStore: ReadStore {
    /// Replaces the value atomically: a reader sees the old value or the new one, never a mix.
    fn set(&mut self, key: &Key, value: &[u8]) -> Result<()>;
    /// Writes a value no committed data refers to yet, flushed to the medium but not atomic. An existing
    /// key is replaced through `set`.
    fn set_new(&mut self, key: &Key, value: &[u8]) -> Result<()>;
    /// Removes the value; absent is Ok.
    fn erase(&mut self, key: &Key) -> Result<()>;
    /// Removes `prefix` and every key under `prefix/`. Absent is Ok.
    fn erase_prefix(&mut self, prefix: &Key) -> Result<()>;
    /// Moves `from` and every key under `from/` to `to`. `to` present, `from` absent, or `to` under
    /// `from` is `Error::Invalid`.
    fn rename_prefix(&mut self, from: &Key, to: &Key) -> Result<()>;
}

/// Whether `key` is `prefix` or lies under it.
pub(crate) fn is_under(key: &str, prefix: &str) -> bool {
    key == prefix || key.strip_prefix(prefix).is_some_and(|rest| rest.starts_with('/'))
}

/// The entries of a sorted map under `prefix/`; a contiguous range of the map.
pub(crate) fn subtree<'m, V>(map: &'m BTreeMap<String, V>, prefix: &str) -> impl Iterator<Item = (&'m String, &'m V)> {
    let folder = format!("{prefix}/");
    map.range(folder.clone()..).take_while(move |(key, _)| key.starts_with(folder.as_str()))
}

/// The direct children of `prefix` in a sorted map of keys.
pub(crate) fn children<V>(map: &BTreeMap<String, V>, prefix: Option<&Key>) -> Result<Vec<String>> {
    let mut names = BTreeSet::new();
    match prefix {
        None => {
            for key in map.keys() {
                insert_child(&mut names, key)?;
            }
        }
        Some(prefix) => {
            let skip = prefix.as_str().len() + 1;
            for (key, _) in subtree(map, prefix.as_str()) {
                if let Some(rest) = key.get(skip..) {
                    insert_child(&mut names, rest)?;
                }
            }
        }
    }
    Ok(names.into_iter().collect())
}

fn insert_child(names: &mut BTreeSet<String>, rest: &str) -> Result<()> {
    let name = rest.split('/').next().unwrap_or(rest);
    if !names.contains(name) {
        names.insert(name.to_string());
        if names.len() > MAX_LISTED {
            return Err(too_many());
        }
    }
    Ok(())
}

/// The error for a listing, erase or index past [`MAX_LISTED`] entries.
pub(crate) fn too_many() -> Error {
    Error::Limit(format!("more than {MAX_LISTED} entries in one folder of the results store"))
}

/// The bytes `offset..offset + len` of a value `size` bytes long, as a range of that value.
/// `Error::Invalid` when the range is past its end.
pub(crate) fn value_range(size: u64, offset: u64, len: u64) -> Result<Range<usize>> {
    let end = offset
        .checked_add(len)
        .filter(|&end| end <= size)
        .ok_or_else(|| Error::Invalid(format!("a range of {len} bytes at {offset} is past the end of a {size}-byte value")))?;
    match (usize::try_from(offset), usize::try_from(end)) {
        (Ok(start), Ok(end)) => Ok(start..end),
        _ => Err(Error::Invalid("a value range does not fit this platform".into())),
    }
}
