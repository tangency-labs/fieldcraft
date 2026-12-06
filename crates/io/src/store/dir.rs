//! [`DirStore`]: a folder of files beside the model, one file per value. Native builds only (the
//! browser has no folders).

use std::path::{Path, PathBuf};

use super::{Key, MAX_LISTED, ReadStore, WriteStore, is_under, too_many, value_range};
use crate::fs::{io_error, read_capped, sync_dir, temp_beside, write_synced};
use crate::{Error, Result};

/// A folder whose files are the values. Only the folder's own tree is touched; a symbolic link anywhere
/// in a key's path is refused.
pub struct DirStore {
    root: PathBuf,
}

fn linked(path: &Path) -> Error {
    Error::Invalid(format!("`{}` is a symbolic link; results folders do not follow links", path.display()))
}

/// The file or folder at `path`, `None` when absent; a symbolic link or anything else is refused.
fn entry_kind(path: &Path) -> Result<Option<std::fs::Metadata>> {
    match std::fs::symlink_metadata(path) {
        Ok(meta) if meta.file_type().is_symlink() => Err(linked(path)),
        Ok(meta) => Ok(Some(meta)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(io_error(path, e)),
    }
}

/// The metadata of the value file at `path`, `None` when absent; a folder there is refused.
fn value_meta(path: &Path) -> Result<Option<std::fs::Metadata>> {
    match entry_kind(path)? {
        Some(meta) if meta.is_file() => Ok(Some(meta)),
        Some(_) => Err(Error::Invalid(format!("`{}` is a folder, not a value", path.display()))),
        None => Ok(None),
    }
}

/// Creates `path` with `value`, flushed; on failure no partial file is left.
fn write_new(path: &Path, value: &[u8]) -> Result<()> {
    write_synced(path, value).map_err(|e| {
        let _ = std::fs::remove_file(path);
        io_error(path, e)
    })
}

fn parent_of(path: &Path) -> Result<&Path> {
    path.parent().ok_or_else(|| Error::Invalid(format!("`{}` has no folder", path.display())))
}

/// Walks the folders of `top` (pre-order) into `folders` and its files into `files`, refusing links.
fn collect_tree(top: &Path, files: &mut Vec<PathBuf>, folders: &mut Vec<PathBuf>) -> Result<()> {
    let mut pending = vec![top.to_path_buf()];
    while let Some(dir) = pending.pop() {
        folders.push(dir.clone());
        for entry in std::fs::read_dir(&dir).map_err(|e| io_error(&dir, e))? {
            let path = entry.map_err(|e| io_error(&dir, e))?.path();
            let meta = std::fs::symlink_metadata(&path).map_err(|e| io_error(&path, e))?;
            if meta.file_type().is_symlink() {
                return Err(linked(&path));
            } else if meta.is_dir() {
                pending.push(path);
            } else if meta.is_file() {
                files.push(path);
            } else {
                return Err(Error::Invalid(format!("`{}` is neither a file nor a folder", path.display())));
            }
            if files.len() + folders.len() + pending.len() > MAX_LISTED {
                return Err(too_many());
            }
        }
    }
    Ok(())
}

impl DirStore {
    /// Opens the folder `root`, which must exist and must not be a symbolic link.
    pub fn open(root: &Path) -> Result<DirStore> {
        let meta = std::fs::symlink_metadata(root).map_err(|e| io_error(root, e))?;
        if !meta.is_dir() {
            return Err(Error::Invalid(format!("`{}` is not a results folder", root.display())));
        }
        Ok(DirStore { root: root.to_path_buf() })
    }

    /// Creates the missing folders of `dir` (a folder under the root), top down, flushing each new
    /// entry into its parent: a crash cannot then lose a folder that holds committed values.
    fn make_folders(&self, dir: &Path) -> Result<()> {
        let relative = dir.strip_prefix(&self.root).map_err(|_| Error::Invalid(format!("`{}` is outside the results folder", dir.display())))?;
        let mut at = self.root.clone();
        for component in relative.components() {
            at.push(component);
            match std::fs::create_dir(&at) {
                Ok(()) => sync_dir(&at),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(e) => return Err(io_error(&at, e)),
            }
        }
        Ok(())
    }

    /// The path of `key` under the root. Each existing component is checked on the way: a folder for
    /// every component but the last, a file or a folder for the last, never a link.
    fn path(&self, key: &Key) -> Result<PathBuf> {
        let segments: Vec<&str> = key.as_str().split('/').collect();
        let last = segments.len().saturating_sub(1);
        let mut path = self.root.clone();
        for (i, segment) in segments.iter().enumerate() {
            path.push(segment);
            let Some(meta) = entry_kind(&path)? else { continue };
            if i < last && !meta.is_dir() {
                return Err(Error::Invalid(format!("`{}` is not a folder", path.display())));
            }
            if i == last && !meta.is_file() && !meta.is_dir() {
                return Err(Error::Invalid(format!("`{}` is neither a file nor a folder", path.display())));
            }
        }
        Ok(path)
    }
}

impl ReadStore for DirStore {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>> {
        let path = self.path(key)?;
        if value_meta(&path)?.is_none() {
            return Ok(None);
        }
        read_capped(&path, max).map(Some)
    }

    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>> {
        use std::io::{Read, Seek, SeekFrom};
        let path = self.path(key)?;
        let Some(meta) = value_meta(&path)? else { return Ok(None) };
        value_range(meta.len(), offset, len)?;
        let mut file = std::fs::File::open(&path).map_err(|e| io_error(&path, e))?;
        file.seek(SeekFrom::Start(offset)).map_err(|e| io_error(&path, e))?;
        let mut bytes = Vec::new();
        file.take(len).read_to_end(&mut bytes).map_err(|e| io_error(&path, e))?;
        if bytes.len() as u64 != len {
            return Err(Error::Invalid(format!("`{}` changed while it was read", key.as_str())));
        }
        Ok(Some(bytes))
    }

    fn len(&self, key: &Key) -> Result<Option<u64>> {
        let path = self.path(key)?;
        Ok(value_meta(&path)?.map(|meta| meta.len()))
    }

    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>> {
        let dir = match prefix {
            None => self.root.clone(),
            Some(prefix) => self.path(prefix)?,
        };
        let entries = match std::fs::read_dir(&dir) {
            Ok(entries) => entries,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Vec::new()),
            Err(e) => return Err(io_error(&dir, e)),
        };
        let mut names: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
        for entry in entries {
            let entry = entry.map_err(|e| io_error(&dir, e))?;
            // Names that are not key segments (the temporary files start with `.`) are not listed.
            let Ok(name) = entry.file_name().into_string() else { continue };
            if Key::new(&name).is_err() {
                continue;
            }
            names.insert(name);
            if names.len() > MAX_LISTED {
                return Err(too_many());
            }
        }
        Ok(names.into_iter().collect())
    }
}

impl WriteStore for DirStore {
    fn set(&mut self, key: &Key, value: &[u8]) -> Result<()> {
        let path = self.path(key)?;
        value_meta(&path)?;
        self.make_folders(parent_of(&path)?)?;
        let tmp = temp_beside(&path, "store");
        write_new(&tmp, value)?;
        if let Err(e) = std::fs::rename(&tmp, &path) {
            let _ = std::fs::remove_file(&tmp);
            return Err(io_error(&path, e));
        }
        sync_dir(&path);
        Ok(())
    }

    fn set_new(&mut self, key: &Key, value: &[u8]) -> Result<()> {
        let path = self.path(key)?;
        if value_meta(&path)?.is_some() {
            return self.set(key, value);
        }
        self.make_folders(parent_of(&path)?)?;
        write_new(&path, value)?;
        sync_dir(&path);
        Ok(())
    }

    fn erase(&mut self, key: &Key) -> Result<()> {
        let path = self.path(key)?;
        if value_meta(&path)?.is_some() {
            std::fs::remove_file(&path).map_err(|e| io_error(&path, e))?;
            // A lost erase would bring an old chunk back where the fill value now belongs.
            sync_dir(&path);
        }
        Ok(())
    }

    fn erase_prefix(&mut self, prefix: &Key) -> Result<()> {
        let path = self.path(prefix)?;
        let mut files = Vec::new();
        let mut folders = Vec::new();
        match entry_kind(&path)? {
            None => return Ok(()),
            Some(meta) if meta.is_file() => files.push(path.clone()),
            Some(meta) if meta.is_dir() => collect_tree(&path, &mut files, &mut folders)?,
            Some(_) => return Err(Error::Invalid(format!("`{}` is neither a file nor a folder", path.display()))),
        }
        for file in &files {
            std::fs::remove_file(file).map_err(|e| io_error(file, e))?;
        }
        // Pre-order reversed removes each folder after everything beneath it.
        for folder in folders.iter().rev() {
            std::fs::remove_dir(folder).map_err(|e| io_error(folder, e))?;
        }
        sync_dir(&path);
        Ok(())
    }

    fn rename_prefix(&mut self, from: &Key, to: &Key) -> Result<()> {
        let from_path = self.path(from)?;
        let to_path = self.path(to)?;
        if entry_kind(&from_path)?.is_none() {
            return Err(Error::Invalid(format!("nothing to move at `{}`", from.as_str())));
        }
        if entry_kind(&to_path)?.is_some() {
            return Err(Error::Invalid(format!("`{}` is already present", to.as_str())));
        }
        if is_under(to.as_str(), from.as_str()) {
            return Err(Error::Invalid(format!("`{}` cannot move into itself", from.as_str())));
        }
        self.make_folders(parent_of(&to_path)?)?;
        std::fs::rename(&from_path, &to_path).map_err(|e| io_error(&from_path, e))?;
        sync_dir(&from_path);
        sync_dir(&to_path);
        Ok(())
    }
}
