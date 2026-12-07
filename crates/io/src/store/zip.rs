//! [`ZipStore`]: the stored entries of a `.fieldcraft` ZIP under a prefix, read in place.

use std::collections::BTreeMap;
use std::io::Cursor;
use std::ops::Range;

use flate2::Crc;

use super::{Key, MAX_LISTED, ReadStore, children, too_many, value_range};
use crate::{Error, Result};

/// Where an entry's bytes are in the package, and their CRC-32.
struct Entry {
    range: Range<usize>,
    crc: u32,
}

/// The index of a ZIP package's stored entries under a prefix. Read-only.
pub struct ZipStore<'a> {
    bytes: &'a [u8],
    index: BTreeMap<String, Entry>,
}

impl<'a> ZipStore<'a> {
    /// Indexes the entries named `prefix` + key. Each must be stored (not compressed), its data inside
    /// `bytes`, and its key valid; anything else is `Error::Invalid`.
    pub fn new(bytes: &'a [u8], prefix: &str) -> Result<ZipStore<'a>> {
        let mut archive = zip::ZipArchive::new(Cursor::new(bytes)).map_err(|e| Error::Invalid(format!("not a ZIP package: {e}")))?;
        let mut index = BTreeMap::new();
        for i in 0..archive.len() {
            let file = archive.by_index_raw(i).map_err(|e| Error::Invalid(format!("damaged ZIP entry {i}: {e}")))?;
            let name = file.name().map_err(|e| Error::Invalid(format!("damaged ZIP entry {i}: {e}")))?.to_string();
            let Some(rest) = name.strip_prefix(prefix) else { continue };
            if name.ends_with('/') {
                continue;
            }
            let key = Key::new(rest)?;
            if !matches!(file.compression(), zip::CompressionMethod::Stored) {
                return Err(Error::Invalid(format!("results entry `{name}` is compressed; results are stored")));
            }
            if file.size() != file.compressed_size() {
                return Err(Error::Invalid(format!("results entry `{name}` has a stored size that differs from its size")));
            }
            let start = file.data_start().ok_or_else(|| Error::Invalid(format!("results entry `{name}` has no data")))?;
            let end = start
                .checked_add(file.size())
                .filter(|&end| end <= bytes.len() as u64)
                .ok_or_else(|| Error::Invalid(format!("results entry `{name}` lies past the end of the package")))?;
            let (Ok(start), Ok(end)) = (usize::try_from(start), usize::try_from(end)) else {
                return Err(Error::Invalid(format!("results entry `{name}` does not fit this platform")));
            };
            if index.len() >= MAX_LISTED {
                return Err(too_many());
            }
            let entry = Entry { range: start..end, crc: file.crc32() };
            if index.insert(key.as_str().to_string(), entry).is_some() {
                return Err(Error::Invalid(format!("results entry `{name}` is listed twice")));
            }
        }
        Ok(ZipStore { bytes, index })
    }

    /// The entries in key order, their bytes borrowed from the package. `new` has checked each range lies inside it.
    pub fn entries(&self) -> impl Iterator<Item = (&str, &[u8])> + '_ {
        self.index.iter().filter_map(|(key, entry)| self.bytes.get(entry.range.clone()).map(|data| (key.as_str(), data)))
    }

    fn data(&self, key: &Key, entry: &Entry) -> Result<&[u8]> {
        let data = self.bytes.get(entry.range.clone());
        data.ok_or_else(|| Error::Invalid(format!("results entry `{}` lies past the end of the package", key.as_str())))
    }
}

impl ReadStore for ZipStore<'_> {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>> {
        let Some(entry) = self.index.get(key.as_str()) else { return Ok(None) };
        let data = self.data(key, entry)?;
        if data.len() as u64 > max {
            return Err(Error::Limit(format!("`{}` is longer than {max} bytes", key.as_str())));
        }
        let mut crc = Crc::new();
        crc.update(data);
        if crc.sum() != entry.crc {
            return Err(Error::Invalid(format!("results entry `{}` is damaged", key.as_str())));
        }
        Ok(Some(data.to_vec()))
    }

    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>> {
        let Some(entry) = self.index.get(key.as_str()) else { return Ok(None) };
        let range = value_range(entry.range.len() as u64, offset, len)?;
        Ok(self.data(key, entry)?.get(range).map(<[u8]>::to_vec))
    }

    fn len(&self, key: &Key) -> Result<Option<u64>> {
        Ok(self.index.get(key.as_str()).map(|e| e.range.len() as u64))
    }

    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>> {
        children(&self.index, prefix)
    }
}
