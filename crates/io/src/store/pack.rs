//! The digest of a packed entry list: the `results/` aggregate of a `.fieldcraft` manifest.

use sha2::{Digest, Sha256};

use super::Key;
use crate::{Error, Result};

/// Entry count, total value bytes and SHA-256 (64 lower-case hex) of a packed list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PackDigest {
    pub entries: u64,
    pub bytes: u64,
    pub sha256: String,
}

/// SHA-256 over the entries in key order, each as the key length (u64 LE), the key, the value length
/// (u64 LE) and SHA-256 of the value. Keys must be valid and strictly ascending, else `Error::Invalid`.
pub fn pack_digest(entries: &[(String, Vec<u8>)]) -> Result<PackDigest> {
    if entries.windows(2).any(|pair| pair[0].0 >= pair[1].0) {
        return Err(Error::Invalid("packed entries are not in strictly ascending key order".into()));
    }
    let mut hasher = Sha256::new();
    let mut bytes: u64 = 0;
    for (key, value) in entries {
        Key::new(key)?;
        hasher.update((key.len() as u64).to_le_bytes());
        hasher.update(key.as_bytes());
        let len = value.len() as u64;
        hasher.update(len.to_le_bytes());
        hasher.update(Sha256::digest(value));
        bytes = bytes.checked_add(len).ok_or_else(|| Error::Limit("packed entries exceed 2^64 bytes".into()))?;
    }
    let digest = hasher.finalize();
    Ok(PackDigest { entries: entries.len() as u64, bytes, sha256: crate::hex(&digest) })
}
