//! [`MemoryStore`]: the store in memory, on every platform.

use std::collections::BTreeMap;

use super::{Key, MAX_LISTED, ReadStore, WriteStore, children, is_under, subtree, too_many, value_range};
use crate::{Error, Result};

/// Values in a sorted map. Its budget caps the sum of the value lengths.
pub struct MemoryStore {
    map: BTreeMap<String, Vec<u8>>,
    used: u64,
    budget: u64,
}

impl MemoryStore {
    pub fn new(budget: u64) -> MemoryStore {
        MemoryStore { map: BTreeMap::new(), used: 0, budget }
    }

    /// The entries in key order.
    pub fn into_sorted(self) -> Vec<(String, Vec<u8>)> {
        self.map.into_iter().collect()
    }

    /// Whether `prefix` is a key or has keys under it.
    fn present(&self, prefix: &str) -> bool {
        self.map.contains_key(prefix) || subtree(&self.map, prefix).next().is_some()
    }

    /// The keys at or under `prefix`, at most [`MAX_LISTED`].
    fn keys_under(&self, prefix: &str) -> Result<Vec<String>> {
        let mut keys: Vec<String> = subtree(&self.map, prefix).take(MAX_LISTED + 1).map(|(k, _)| k.clone()).collect();
        if self.map.contains_key(prefix) {
            keys.push(prefix.to_string());
        }
        if keys.len() > MAX_LISTED { Err(too_many()) } else { Ok(keys) }
    }

    fn remove(&mut self, key: &str) -> Option<Vec<u8>> {
        let value = self.map.remove(key)?;
        self.used = self.used.saturating_sub(value.len() as u64);
        Some(value)
    }

    /// Refuses a key under a value: the folder store cannot hold a file and a folder of one name.
    fn check_ancestors(&self, key: &str) -> Result<()> {
        for (end, _) in key.match_indices('/') {
            let ancestor = key.get(..end).unwrap_or_default();
            if self.map.contains_key(ancestor) {
                return Err(Error::Invalid(format!("`{ancestor}` is a value, not a folder")));
            }
        }
        Ok(())
    }

    /// A value cannot share a key with a folder, nor with a key above it: the folder store cannot
    /// hold both, so neither store does.
    fn put(&mut self, key: &Key, value: &[u8]) -> Result<()> {
        self.check_ancestors(key.as_str())?;
        if subtree(&self.map, key.as_str()).next().is_some() {
            return Err(Error::Invalid(format!("`{}` is a folder, not a value", key.as_str())));
        }
        let old = self.map.get(key.as_str()).map_or(0, |v| v.len() as u64);
        let used = self.used.saturating_sub(old).checked_add(value.len() as u64);
        let used =
            used.filter(|&u| u <= self.budget).ok_or_else(|| Error::Limit(format!("the memory store would hold more than {} bytes", self.budget)))?;
        self.map.insert(key.as_str().to_string(), value.to_vec());
        self.used = used;
        Ok(())
    }
}

impl ReadStore for MemoryStore {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>> {
        match self.map.get(key.as_str()) {
            None => Ok(None),
            Some(value) if value.len() as u64 > max => Err(Error::Limit(format!("`{}` is longer than {max} bytes", key.as_str()))),
            Some(value) => Ok(Some(value.clone())),
        }
    }

    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>> {
        let Some(value) = self.map.get(key.as_str()) else { return Ok(None) };
        let range = value_range(value.len() as u64, offset, len)?;
        Ok(value.get(range).map(<[u8]>::to_vec))
    }

    fn len(&self, key: &Key) -> Result<Option<u64>> {
        Ok(self.map.get(key.as_str()).map(|v| v.len() as u64))
    }

    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>> {
        children(&self.map, prefix)
    }
}

impl WriteStore for MemoryStore {
    fn set(&mut self, key: &Key, value: &[u8]) -> Result<()> {
        self.put(key, value)
    }

    fn set_new(&mut self, key: &Key, value: &[u8]) -> Result<()> {
        self.put(key, value)
    }

    fn erase(&mut self, key: &Key) -> Result<()> {
        self.remove(key.as_str());
        Ok(())
    }

    fn erase_prefix(&mut self, prefix: &Key) -> Result<()> {
        for key in self.keys_under(prefix.as_str())? {
            self.remove(&key);
        }
        Ok(())
    }

    fn rename_prefix(&mut self, from: &Key, to: &Key) -> Result<()> {
        if !self.present(from.as_str()) {
            return Err(Error::Invalid(format!("nothing to move at `{}`", from.as_str())));
        }
        if self.present(to.as_str()) {
            return Err(Error::Invalid(format!("`{}` is already present", to.as_str())));
        }
        if is_under(to.as_str(), from.as_str()) {
            return Err(Error::Invalid(format!("`{}` cannot move into itself", from.as_str())));
        }
        self.check_ancestors(to.as_str())?;
        let moved: Vec<(String, Vec<u8>)> = self
            .keys_under(from.as_str())?
            .into_iter()
            .filter_map(|key| {
                let value = self.map.remove(&key)?;
                let suffix = key.get(from.as_str().len()..).unwrap_or_default();
                Some((format!("{}{suffix}", to.as_str()), value))
            })
            .collect();
        // A move keeps every value, so the bytes held do not change.
        self.map.extend(moved);
        Ok(())
    }
}
