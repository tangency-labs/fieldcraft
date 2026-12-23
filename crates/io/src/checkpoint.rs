//! Explicit native CPU-fluid restart files, separate from a saved project's display results.
//!
//! The host grants the path. A compact header identifies the original inputs/settings, followed
//! by streamed solver state and its SHA-256. Failed writes never publish a partial replacement.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use fieldcraft_lbm::checkpoint::Store;
use sha2::{Digest, Sha256};

use crate::{Error, Result, fs};

const MAGIC_V1: &[u8; 8] = b"FCLBM001";
const MAGIC: &[u8; 8] = b"FCLBM002";
/// Bytes before the description of the run's inputs, whose length is the last four.
const HEADER: usize = 108;
/// The longest description kept; without one a refusal names no field.
const MAX_INPUTS: usize = 256 * 1024;

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}
fn io(e: std::io::Error) -> Error {
    Error::Io(format!("CPU checkpoint: {e}"))
}
fn lbm(e: Error) -> fieldcraft_lbm::Error {
    fieldcraft_lbm::Error::Invalid(e.to_string())
}

/// Which checkpoint generation to resume from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ResumeMode {
    #[default]
    None,
    Newest,
    Previous,
}

/// Storage policy and byte bound for [`CpuCheckpoint::new`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CheckpointOptions {
    pub every: u64,
    pub resume: ResumeMode,
    pub extend: bool,
    pub keep: u8,
    pub overwrite: bool,
    pub max_bytes: u64,
}

impl CheckpointOptions {
    pub fn fresh(every: u64, max_bytes: u64) -> Self {
        Self { every, resume: ResumeMode::None, extend: false, keep: 1, overwrite: false, max_bytes }
    }
}

/// Path of the previous checkpoint generation beside `path` (`<path>.prev`).
pub fn previous_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".prev");
    PathBuf::from(s)
}

/// Full and length-split checkpoint identities.
///
/// `base` hashes everything except the step's planned length (`end_time`/`steps`), its `time_step`
/// and `max_steps`, so `extend: true` can lengthen a run while refusing any change to the domain,
/// physics, geometry or other caps. The solver's state holds the time step solved with, and
/// refuses another.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RunIdentity {
    pub full: [u8; 32],
    pub base: [u8; 32],
    pub steps: Option<u64>,
    pub end_time: Option<f64>,
    pub max_steps: u64,
}

impl RunIdentity {
    /// Single-hash identity for callers and tests without split length metadata.
    pub fn exact(full: [u8; 32], max_steps: u64) -> Self {
        Self { full, base: full, steps: None, end_time: None, max_steps }
    }
}

/// The inputs of fluid step `step` and the caps `settings`, as JSON: what [`CpuCheckpoint`] keeps
/// beside the identity to name what changed. Empty when it would be too long to keep.
pub fn describe(model: &fieldcraft_model::Model, step: &str, settings: &serde_json::Value) -> Vec<u8> {
    let Some(inputs) = model.step_inputs_without_length(step) else { return Vec::new() };
    let mut out = Capped(Vec::new());
    match serde_json::to_writer(&mut out, &(inputs.flow(), settings)) {
        Ok(()) => out.0,
        Err(_) => Vec::new(),
    }
}

/// Holds at most [`MAX_INPUTS`] bytes.
struct Capped(Vec<u8>);
impl Write for Capped {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if self.0.len().saturating_add(bytes.len()) > MAX_INPUTS {
            return Err(std::io::Error::other("the description is too long"));
        }
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Most differing input fields named in one mismatch error.
const MAX_CHANGED_FIELDS: usize = 4;

/// The first few fields whose values differ between two descriptions, as `` `a.b`, `c` ``.
fn changed(old: &[u8], new: &[u8]) -> Option<String> {
    fn walk(old: &serde_json::Value, new: &serde_json::Value, path: &str, out: &mut Vec<String>) {
        use serde_json::Value::{Array, Object};
        let below = |key: &str| if path.is_empty() { key.to_string() } else { format!("{path}.{key}") };
        match (old, new) {
            _ if old == new || out.len() >= MAX_CHANGED_FIELDS => {}
            (Object(a), Object(b)) => {
                for (key, v) in a {
                    walk(v, b.get(key).unwrap_or(&serde_json::Value::Null), &below(key), out);
                }
                for (key, v) in b.iter().filter(|(key, _)| !a.contains_key(*key)) {
                    walk(&serde_json::Value::Null, v, &below(key), out);
                }
            }
            (Array(a), Array(b)) if a.len() == b.len() && a.iter().any(|v| v.is_object()) => {
                for (i, (a, b)) in a.iter().zip(b).enumerate() {
                    walk(a, b, &below(&i.to_string()), out);
                }
            }
            _ => out.push(format!("`{path}`")),
        }
    }
    let read = |bytes: &[u8]| serde_json::from_slice::<(serde_json::Value, serde_json::Value)>(bytes).ok();
    let ((old_inputs, old_caps), (new_inputs, new_caps)) = (read(old)?, read(new)?);
    let mut out = Vec::new();
    walk(&old_inputs, &new_inputs, "", &mut out);
    walk(&old_caps, &new_caps, "", &mut out);
    (!out.is_empty()).then(|| out.join(", "))
}

/// Original step inputs, actual triangulated obstacles and CPU execution settings. Geometry
/// coordinates retain their bits, so rebuilding a different tessellation refuses a restart.
pub fn identity(definition: [u8; 32], settings: &[u8], obstacles: &[fieldcraft_lbm::Obstacle]) -> [u8; 32] {
    let mut h = Sha256::new();
    // The first container's tag, whatever the container written today: a changed tag here would
    // refuse every checkpoint saved before it.
    h.update(MAGIC_V1);
    h.update(env!("CARGO_PKG_VERSION").as_bytes());
    h.update(definition);
    h.update((settings.len() as u64).to_le_bytes());
    h.update(settings);
    h.update((obstacles.len() as u64).to_le_bytes());
    for o in obstacles {
        h.update((o.body.len() as u64).to_le_bytes());
        h.update(o.body.as_bytes());
        h.update((o.surface.points().len() as u64).to_le_bytes());
        for p in o.surface.points() {
            for v in p {
                h.update(v.to_bits().to_le_bytes());
            }
        }
        h.update((o.surface.triangles().len() as u64).to_le_bytes());
        for t in o.surface.triangles() {
            for v in t {
                h.update(v.to_le_bytes());
            }
        }
        h.update((o.surface.tri_face().len() as u64).to_le_bytes());
        for v in o.surface.tri_face() {
            h.update(v.to_le_bytes());
        }
        h.update((o.faces.len() as u64).to_le_bytes());
        for face in &o.faces {
            h.update((face.len() as u64).to_le_bytes());
            h.update(face.as_bytes());
        }
    }
    h.finalize().into()
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    struct Temp(PathBuf);
    impl Temp {
        fn new() -> std::io::Result<Self> {
            static SEQ: AtomicU64 = AtomicU64::new(0);
            let p = std::env::temp_dir().join(format!("fieldcraft-checkpoint-test-{}-{}", std::process::id(), SEQ.fetch_add(1, Ordering::Relaxed)));
            std::fs::create_dir(&p)?;
            Ok(Self(p))
        }
        fn file(&self) -> PathBuf {
            self.0.join("flow.restart")
        }
    }
    impl Drop for Temp {
        fn drop(&mut self) {
            if let Ok(entries) = std::fs::read_dir(&self.0) {
                for e in entries.flatten() {
                    let _ = std::fs::remove_file(e.path());
                }
            }
            let _ = std::fs::remove_dir(&self.0);
        }
    }
    fn save(store: &mut CpuCheckpoint, bytes: &[u8]) -> fieldcraft_lbm::Result<()> {
        store.save(7, &mut |w| w.write_all(bytes).map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string())))
    }
    fn load(store: &mut CpuCheckpoint, expected: &[u8]) -> fieldcraft_lbm::Result<bool> {
        load_at(store, expected, 7)
    }
    fn load_at(store: &mut CpuCheckpoint, expected: &[u8], step: u64) -> fieldcraft_lbm::Result<bool> {
        store.load(&mut |r| {
            let mut b = vec![0; expected.len()];
            r.read_exact(&mut b).map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))?;
            if b != expected {
                return Err(fieldcraft_lbm::Error::Invalid("wrong payload".into()));
            }
            Ok(step)
        })
    }
    #[test]
    fn atomic_failure_keeps_the_last_valid_checkpoint_and_resume_verifies_every_byte() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let id = RunIdentity::exact([3; 32], 10_000_000);
        let mut store = CpuCheckpoint::new(path.clone(), id, CheckpointOptions::fresh(11, 4096)).unwrap();
        save(&mut store, b"previous state").unwrap();
        let previous = std::fs::read(&path).unwrap();
        save(&mut store, b"original state").unwrap();
        let original = std::fs::read(&path).unwrap();
        assert_ne!(original, previous, "successful replacement of an existing native file");
        assert!(
            store
                .save(8, &mut |w| {
                    w.write_all(b"partial").unwrap();
                    Err(fieldcraft_lbm::Error::Invalid("interrupted writer".into()))
                })
                .is_err()
        );
        assert_eq!(std::fs::read(&path).unwrap(), original);
        assert_eq!(std::fs::read_dir(&temp.0).unwrap().count(), 1, "no partial temp remains");
        let resume_opts = CheckpointOptions { every: 19, resume: ResumeMode::Newest, ..CheckpointOptions::fresh(19, 4096) };
        let mut resumed = CpuCheckpoint::new(path.clone(), id, resume_opts).unwrap();
        assert!(load(&mut resumed, b"original state").unwrap());
        assert_eq!(resumed.resumed_from, Some(7));
        assert_eq!(resumed.last_step, Some(7));
        assert!(!load(&mut resumed, b"original state").unwrap(), "load once");
        assert!(CpuCheckpoint::new(path.clone(), RunIdentity::exact([4; 32], 10_000_000), resume_opts).is_err(), "changed identity");
        let mut damaged = original.clone();
        damaged[HEADER] ^= 1;
        std::fs::write(&path, &damaged).unwrap();
        let mut damaged_store = CpuCheckpoint::new(path.clone(), id, resume_opts).unwrap();
        assert!(
            damaged_store
                .load(&mut |r| {
                    let mut b = [0; 14];
                    r.read_exact(&mut b).unwrap();
                    Ok(7)
                })
                .is_err(),
            "checksum"
        );
        // The header's cap, length and step are checked too: a lower saved cap would pass `extend`.
        let mut damaged = original.clone();
        damaged[72] ^= 0x80;
        std::fs::write(&path, &damaged).unwrap();
        let extend = CheckpointOptions { extend: true, ..resume_opts };
        let e = load(&mut CpuCheckpoint::new(path.clone(), id, extend).unwrap(), b"original state").unwrap_err().to_string();
        assert!(e.contains("checksum"), "{e}");
        std::fs::write(&path, &original[..original.len() - 1]).unwrap();
        assert!(load(&mut CpuCheckpoint::new(path.clone(), id, resume_opts).unwrap(), b"original state").is_err(), "truncated footer");
        let mut trailing = original;
        trailing.push(0);
        std::fs::write(&path, trailing).unwrap();
        assert!(load(&mut CpuCheckpoint::new(path, id, resume_opts).unwrap(), b"original state").is_err(), "trailing data");
    }
    #[test]
    fn byte_cap_and_unrelated_existing_outputs_are_refused() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        std::fs::write(&path, b"unrelated output").unwrap();
        assert!(CpuCheckpoint::new(path.clone(), RunIdentity::exact([0; 32], 10_000_000), CheckpointOptions::fresh(11, 4096)).is_err());
        std::fs::remove_file(&path).unwrap();
        let bound = HEADER as u64 + 40;
        let mut store = CpuCheckpoint::new(path.clone(), RunIdentity::exact([0; 32], 10_000_000), CheckpointOptions::fresh(11, bound)).unwrap();
        assert!(store.save(1, &mut |w| w.write_all(&[0; 41]).map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).is_err());
        assert!(!path.exists());
        assert_eq!(std::fs::read_dir(&temp.0).unwrap().count(), 0);
    }
    #[test]
    fn legacy_fclbm001_resumes_without_extend_and_refuses_extend() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let full = [9; 32];
        let payload = b"legacy payload";
        let sum: [u8; 32] = Sha256::digest(payload).into();
        let mut bytes = Vec::new();
        bytes.extend_from_slice(MAGIC_V1);
        bytes.extend_from_slice(&full);
        bytes.extend_from_slice(payload);
        bytes.extend_from_slice(&sum);
        std::fs::write(&path, &bytes).unwrap();
        let id = RunIdentity { full, base: [8; 32], steps: Some(10), end_time: None, max_steps: 100 };
        let mut ok =
            CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, ..CheckpointOptions::fresh(5, 4096) }).unwrap();
        assert!(load(&mut ok, payload).unwrap());
        let err = CpuCheckpoint::new(path, id, CheckpointOptions { resume: ResumeMode::Newest, extend: true, ..CheckpointOptions::fresh(5, 4096) })
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("FCLBM001"), "{err}");
    }
    #[test]
    fn a_refused_checkpoint_names_what_changed() {
        let old = br#"[{"faces":[1,2],"materials":{"Oil":{"density":1.0,"viscosity":0.1}},"zones":[{"a":1}]},{"max_cells":5}]"#;
        let new = br#"[{"faces":[1,3],"materials":{"Oil":{"density":1.0,"viscosity":0.2}},"zones":[{"a":1,"b":2}]},{"max_cells":6}]"#;
        assert_eq!(changed(old, new).unwrap(), "`faces`, `materials.Oil.viscosity`, `zones.0.b`, `max_cells`");
        assert_eq!(changed(old, old), None);
        assert_eq!(changed(b"", new), None);
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let options = CheckpointOptions::fresh(10, 4096);
        let id = RunIdentity::exact([1; 32], 100);
        save(&mut CpuCheckpoint::described(path.clone(), id, old.to_vec(), options).unwrap(), b"state").unwrap();
        let resume = CheckpointOptions { resume: ResumeMode::Newest, ..options };
        assert!(load(&mut CpuCheckpoint::described(path.clone(), id, old.to_vec(), resume).unwrap(), b"state").unwrap());
        let e = CpuCheckpoint::described(path, RunIdentity::exact([2; 32], 100), new.to_vec(), resume).err().unwrap().to_string();
        assert!(e.contains("differ (`faces`, `materials.Oil.viscosity`"), "{e}");
    }
    #[test]
    fn the_run_identity_is_the_one_fclbm001_files_hold() {
        // FCLBM001's identity of a run without obstacles, written out: its tag, the package
        // version, the definition, the settings with their length, and no obstacle.
        let mut h = Sha256::new();
        h.update(b"FCLBM001");
        h.update(env!("CARGO_PKG_VERSION").as_bytes());
        h.update([7u8; 32]);
        h.update(8u64.to_le_bytes());
        h.update(b"settings");
        h.update(0u64.to_le_bytes());
        assert_eq!(identity([7; 32], b"settings", &[]), <[u8; 32]>::from(h.finalize()));
    }
    #[test]
    fn split_identity_allows_extension_and_refuses_shortening_or_lower_cap() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let base = [5; 32];
        let id1 = RunIdentity { full: [1; 32], base, steps: Some(100), end_time: None, max_steps: 200 };
        let mut store = CpuCheckpoint::new(path.clone(), id1, CheckpointOptions::fresh(10, 4096)).unwrap();
        save(&mut store, b"state").unwrap();

        let id_longer = RunIdentity { full: [2; 32], base, steps: Some(200), end_time: None, max_steps: 300 };
        let resume_no_ext = CheckpointOptions { resume: ResumeMode::Newest, ..CheckpointOptions::fresh(10, 4096) };
        let resume_ext = CheckpointOptions { extend: true, ..resume_no_ext };
        assert!(CpuCheckpoint::new(path.clone(), id_longer, resume_no_ext).is_err(), "changing length without extend");
        let mut extended = CpuCheckpoint::new(path.clone(), id_longer, resume_ext).unwrap();
        assert!(load(&mut extended, b"state").unwrap());

        let id_shorter = RunIdentity { full: [3; 32], base, steps: Some(50), end_time: None, max_steps: 200 };
        let err = CpuCheckpoint::new(path.clone(), id_shorter, resume_ext).err().unwrap().to_string();
        assert!(err.contains("shorten") && err.contains("steps"), "{err}");

        let id_lower_cap = RunIdentity { full: [4; 32], base, steps: Some(200), end_time: None, max_steps: 150 };
        let err = CpuCheckpoint::new(path.clone(), id_lower_cap, resume_ext).err().unwrap().to_string();
        assert!(err.contains("max_steps"), "{err}");

        let id_other_base = RunIdentity { full: [2; 32], base: [6; 32], steps: Some(200), end_time: None, max_steps: 300 };
        let err = CpuCheckpoint::new(path, id_other_base, resume_ext).err().unwrap().to_string();
        assert!(err.contains("differ"), "{err}");
    }
    #[test]
    fn two_generations_rotate_atomically_recover_from_damage_and_respect_overwrite_and_cap() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let prev_path = previous_path(&path);
        let id = RunIdentity::exact([7; 32], 10_000_000);
        let keep2 = CheckpointOptions { keep: 2, ..CheckpointOptions::fresh(10, 4096) };
        let mut store = CpuCheckpoint::new(path.clone(), id, keep2).unwrap();
        store.save(10, &mut |w| w.write_all(b"gen one").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).unwrap();
        assert!(path.is_file() && !prev_path.exists());
        let gen1 = std::fs::read(&path).unwrap();

        store.save(20, &mut |w| w.write_all(b"gen two").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).unwrap();
        assert_eq!(std::fs::read(&prev_path).unwrap(), gen1);
        let gen2 = std::fs::read(&path).unwrap();
        assert_eq!(store.previous_step, Some(10));
        assert_eq!(store.last_step, Some(20));

        // A failed save leaves both generations intact.
        assert!(
            store
                .save(30, &mut |w| {
                    w.write_all(b"partial").unwrap();
                    Err(fieldcraft_lbm::Error::Invalid("interrupted writer".into()))
                })
                .is_err()
        );
        assert_eq!(std::fs::read(&path).unwrap(), gen2);
        assert_eq!(std::fs::read(&prev_path).unwrap(), gen1);
        assert_eq!(std::fs::read_dir(&temp.0).unwrap().count(), 2, "no partial temp remains");

        // A new run on an existing checkpoint without overwrite is refused; with overwrite it starts over.
        let refuse = CpuCheckpoint::new(path.clone(), id, keep2).err().unwrap().to_string();
        assert!(refuse.contains("resume") && refuse.contains("overwrite"), "{refuse}");
        let mut over = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { overwrite: true, ..keep2 }).unwrap();
        over.save(5, &mut |w| w.write_all(b"restarted").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).unwrap();
        assert!(!prev_path.exists(), "overwrite clears stale previous generation on first save");
        over.save(10, &mut |w| w.write_all(b"restarted 2").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).unwrap();
        assert!(prev_path.is_file());
        let saved_prev = std::fs::read(&prev_path).unwrap();

        // Corrupt newest: default resume reports the damage; resume: Previous loads the older generation.
        let mut damaged = std::fs::read(&path).unwrap();
        damaged[HEADER] ^= 1;
        std::fs::write(&path, &damaged).unwrap();
        let mut newest = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, ..keep2 }).unwrap();
        assert!(load(&mut newest, b"restarted 2").is_err());

        let mut prev_store = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Previous, ..keep2 }).unwrap();
        assert!(load_at(&mut prev_store, b"restarted", 5).unwrap());
        assert_eq!(prev_store.resumed_from, Some(5));
        // Saving after resuming from previous replaces the damaged newest without rotating it over .prev.
        prev_store.save(15, &mut |w| w.write_all(b"recovered 15").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string()))).unwrap();
        assert_eq!(std::fs::read(&prev_path).unwrap(), saved_prev);

        // Combined byte cap counts both files.
        let both = std::fs::metadata(&path).unwrap().len() + std::fs::metadata(&prev_path).unwrap().len();
        assert!(CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, max_bytes: both - 1, ..keep2 }).is_err());
        let mut capped = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, max_bytes: both, ..keep2 }).unwrap();
        assert!(
            capped
                .save(20, &mut |w| w.write_all(b"too large when paired with newest").map_err(|e| fieldcraft_lbm::Error::Invalid(e.to_string())))
                .is_err()
        );
        assert_eq!(std::fs::read(&prev_path).unwrap(), saved_prev);
    }
    #[test]
    fn after_an_extension_the_shorter_previous_generation_stays_usable() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let short = RunIdentity { full: [1; 32], base: [5; 32], steps: Some(100), end_time: None, max_steps: 200 };
        let long = RunIdentity { full: [2; 32], steps: Some(200), max_steps: 300, ..short };
        let keep2 = CheckpointOptions { keep: 2, ..CheckpointOptions::fresh(10, 4096) };
        let newest = CheckpointOptions { resume: ResumeMode::Newest, ..keep2 };
        save(&mut CpuCheckpoint::new(path.clone(), short, keep2).unwrap(), b"short").unwrap();
        let mut extended = CpuCheckpoint::new(path.clone(), long, CheckpointOptions { extend: true, ..newest }).unwrap();
        assert!(load(&mut extended, b"short").unwrap());
        save(&mut extended, b"long").unwrap();
        // The newest is at the new length, the previous one still at the shorter: resuming the
        // newest needs no `extend`, resuming the previous one does.
        let mut again = CpuCheckpoint::new(path.clone(), long, newest).unwrap();
        assert_eq!((again.has_previous, again.previous_step), (true, Some(7)));
        assert!(load(&mut again, b"long").unwrap());
        let previous = CheckpointOptions { resume: ResumeMode::Previous, ..keep2 };
        let e = CpuCheckpoint::new(path.clone(), long, previous).err().unwrap().to_string();
        assert!(e.contains("extend"), "{e}");
        let mut back = CpuCheckpoint::new(path.clone(), long, CheckpointOptions { extend: true, ..previous }).unwrap();
        assert!(load(&mut back, b"short").unwrap());
        // The newest file was not read: no step is claimed for it before a save.
        assert_eq!((back.last_step, back.previous_step), (None, Some(7)));
        // Starting over clears both.
        let mut over = CpuCheckpoint::new(path.clone(), long, CheckpointOptions { overwrite: true, ..keep2 }).unwrap();
        save(&mut over, b"new").unwrap();
        assert!(!previous_path(&path).exists() && !over.has_previous);
    }
    #[test]
    fn overwriting_a_single_generation_leaves_a_file_named_prev_alone() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let id = RunIdentity::exact([1; 32], 10_000_000);
        std::fs::write(previous_path(&path), b"notes").unwrap();
        let one = CheckpointOptions::fresh(10, 4096);
        save(&mut CpuCheckpoint::new(path.clone(), id, one).unwrap(), b"first").unwrap();
        save(&mut CpuCheckpoint::new(path.clone(), id, CheckpointOptions { overwrite: true, ..one }).unwrap(), b"second").unwrap();
        assert_eq!(std::fs::read(previous_path(&path)).unwrap(), b"notes");
        // Kept beside two generations, it is refused rather than replaced.
        assert!(CpuCheckpoint::new(path, id, CheckpointOptions { overwrite: true, keep: 2, ..one }).is_err());
    }
    #[test]
    fn hostile_previous_generation_is_refused() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let prev_path = previous_path(&path);
        let id = RunIdentity::exact([1; 32], 10_000_000);
        let keep2 = CheckpointOptions { keep: 2, ..CheckpointOptions::fresh(10, 4096) };
        let mut store = CpuCheckpoint::new(path.clone(), id, keep2).unwrap();
        save(&mut store, b"newest").unwrap();

        // Missing .prev with resume: Previous.
        let err = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Previous, ..keep2 }).err().unwrap().to_string();
        assert!(err.contains("previous checkpoint"), "{err}");

        // .prev from another model.
        let mut other = CpuCheckpoint::new(prev_path.clone(), RunIdentity::exact([2; 32], 10_000_000), CheckpointOptions::fresh(10, 4096)).unwrap();
        save(&mut other, b"other model").unwrap();
        assert!(CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Previous, ..keep2 }).is_err());
        assert!(CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, ..keep2 }).is_err());

        // .prev is a directory.
        std::fs::remove_file(&prev_path).unwrap();
        std::fs::create_dir(&prev_path).unwrap();
        let err = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Previous, ..keep2 }).err().unwrap().to_string();
        assert!(err.contains("directory"), "{err}");
        let err = CpuCheckpoint::new(path, id, CheckpointOptions { resume: ResumeMode::Newest, ..keep2 }).err().unwrap().to_string();
        assert!(err.contains("directory"), "{err}");
    }

    #[test]
    fn corrupt_previous_payload_is_refused_and_keep_one_from_previous_enforces_pair_bound() {
        let temp = Temp::new().unwrap();
        let path = temp.file();
        let prev_path = previous_path(&path);
        let id = RunIdentity::exact([5; 32], 10_000_000);
        let keep2 = CheckpointOptions { keep: 2, ..CheckpointOptions::fresh(10, 4096) };
        let mut store = CpuCheckpoint::new(path.clone(), id, keep2).unwrap();
        save(&mut store, b"first payload bytes").unwrap();
        save(&mut store, b"second payload bytes").unwrap();
        let valid_prev = std::fs::read(&prev_path).unwrap();
        let mut corrupt_prev = valid_prev.clone();
        corrupt_prev[HEADER + 1] ^= 0xff;
        std::fs::write(&prev_path, &corrupt_prev).unwrap();
        let err = CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Newest, ..keep2 }).err().unwrap().to_string();
        assert!(err.contains("damaged"), "{err}");
        std::fs::write(&prev_path, &valid_prev).unwrap();
        let main_len = std::fs::metadata(&path).unwrap().len();
        let prev_len = valid_prev.len() as u64;
        // Admission rejects an existing pair that already exceeds max_bytes, even with keep: 1.
        let too_tight_for_pair = CheckpointOptions { resume: ResumeMode::Previous, keep: 1, ..CheckpointOptions::fresh(10, main_len + prev_len - 1) };
        let err = CpuCheckpoint::new(path.clone(), id, too_tight_for_pair).err().unwrap().to_string();
        assert!(err.contains("byte bound"), "{err}");
        // When the existing pair fits at admission, a larger save still counts the preserved .prev.
        let tight_for_larger_save = CheckpointOptions { resume: ResumeMode::Previous, keep: 1, ..CheckpointOptions::fresh(10, main_len + prev_len) };
        let mut store = CpuCheckpoint::new(path.clone(), id, tight_for_larger_save).unwrap();
        assert!(load(&mut store, b"first payload bytes").unwrap());
        let err = save(&mut store, b"third payload much larger than second").unwrap_err().to_string();
        assert!(err.contains("byte bound"), "{err}");

        // With overwrite: true and keep: 2, the stale .prev counts in the byte budget until removed.
        let overwrite_tight = CheckpointOptions { overwrite: true, keep: 2, ..CheckpointOptions::fresh(10, prev_len + HEADER as u64 + 32 + 5) };
        let mut fresh = CpuCheckpoint::new(path.clone(), id, overwrite_tight).unwrap();
        let err = save(&mut fresh, b"payload longer than 5").unwrap_err().to_string();
        assert!(err.contains("byte bound"), "{err}");
        let overwrite_ok = CheckpointOptions { overwrite: true, keep: 2, ..CheckpointOptions::fresh(10, prev_len + HEADER as u64 + 32 + 64) };
        let mut fresh = CpuCheckpoint::new(path.clone(), id, overwrite_ok).unwrap();
        save(&mut fresh, b"fresh generation").unwrap();
        assert!(!prev_path.exists(), "stale .prev removed once the fresh save succeeds");

        // Resuming A's .prev refuses to overwrite an intact newest checkpoint from another run B,
        // while still allowing recovery when the newest checkpoint is damaged.
        let mut run_a =
            CpuCheckpoint::new(path.clone(), id, CheckpointOptions { overwrite: true, keep: 2, ..CheckpointOptions::fresh(10, 4096) }).unwrap();
        save(&mut run_a, b"run A gen 1").unwrap();
        save(&mut run_a, b"run A gen 2").unwrap();
        std::fs::remove_file(&path).unwrap();
        let other_id = RunIdentity::exact([9; 32], 10_000_000);
        let mut run_b = CpuCheckpoint::new(path.clone(), other_id, CheckpointOptions { keep: 1, ..CheckpointOptions::fresh(10, 4096) }).unwrap();
        save(&mut run_b, b"run B intact").unwrap();
        let run_b_bytes = std::fs::read(&path).unwrap();
        let err =
            CpuCheckpoint::new(path.clone(), id, CheckpointOptions { resume: ResumeMode::Previous, keep: 2, ..CheckpointOptions::fresh(10, 4096) })
                .err()
                .unwrap()
                .to_string();
        assert!(err.contains("another model"), "{err}");
        assert_eq!(std::fs::read(&path).unwrap(), run_b_bytes, "foreign newest checkpoint must remain untouched");

        // Corrupt the newest checkpoint: recovery from A's .prev must still succeed.
        let mut damaged_main = run_b_bytes;
        damaged_main[HEADER + 1] ^= 0xff;
        std::fs::write(&path, &damaged_main).unwrap();
        let mut recover =
            CpuCheckpoint::new(path, id, CheckpointOptions { resume: ResumeMode::Previous, keep: 2, ..CheckpointOptions::fresh(10, 4096) }).unwrap();
        assert!(load(&mut recover, b"run A gen 1").unwrap());
    }
}

/// One explicitly granted destination. Checkpoints are kept after success and cancellation;
/// callers report the exact path and step, and users deliberately remove or replace them.
pub struct CpuCheckpoint {
    path: PathBuf,
    identity: RunIdentity,
    /// What [`describe`] gave for the run.
    inputs: Vec<u8>,
    every: u64,
    resume: ResumeMode,
    extend: bool,
    keep: u8,
    /// The next save replaces the newest file without keeping it: a fresh run's `overwrite`, or a
    /// resume of the previous generation, whose newer one may be damaged.
    discard_newest: bool,
    /// A verified previous generation of the run being overwritten: gone after the first save.
    stale_previous: bool,
    max_bytes: u64,
    /// The step in the newest file; `None` until this run has read or written that file.
    pub last_step: Option<u64>,
    /// Whether `<path>.prev` holds a generation of this run (looked at when two are kept, or it is
    /// resumed), and its step: `None` in a `FCLBM001` file, whose header has none.
    pub has_previous: bool,
    pub previous_step: Option<u64>,
    pub resumed_from: Option<u64>,
    pub checked_solver_bytes: Option<u64>,
    pub extension: Option<fieldcraft_lbm::checkpoint::Extension>,
}

impl CpuCheckpoint {
    pub fn new(path: PathBuf, identity: RunIdentity, options: CheckpointOptions) -> Result<Self> {
        Self::described(path, identity, Vec::new(), options)
    }

    /// [`CpuCheckpoint::new`] with the run's inputs from [`describe`], so a refused checkpoint names
    /// what changed.
    pub fn described(path: PathBuf, identity: RunIdentity, inputs: Vec<u8>, options: CheckpointOptions) -> Result<Self> {
        if cfg!(target_arch = "wasm32") {
            return Err(Error::Refused("CPU checkpoint/resume currently requires a persistent native filesystem".into()));
        }
        if options.every == 0 {
            return Err(invalid("checkpoint_every must be a positive step count"));
        }
        if !matches!(options.keep, 1 | 2) {
            return Err(invalid("checkpoint_keep must be 1 or 2"));
        }
        if options.overwrite && options.resume != ResumeMode::None {
            return Err(invalid("overwrite and resume cannot both be true"));
        }
        if options.extend && options.resume == ResumeMode::None {
            return Err(invalid("extend requires resume: true or resume: \"previous\""));
        }
        if options.max_bytes < HEADER as u64 + 32 {
            return Err(Error::Limit("checkpoint byte bound is too small".into()));
        }
        let prev_path = previous_path(&path);
        let main_len = fs::regular_file_len(&path)?;
        let prev_len = if options.keep == 2 || options.resume == ResumeMode::Previous { fs::regular_file_len(&prev_path)? } else { None };
        let mut previous_step = None;
        match options.resume {
            ResumeMode::Previous => {
                let Some(plen) = prev_len else {
                    return Err(invalid(format!("previous checkpoint generation does not exist: {}", prev_path.display())));
                };
                previous_step = fs::read_stream(&prev_path, options.max_bytes, |r| {
                    let (header, _) = Header::read(r)?;
                    header.admits(&identity, &inputs, options.extend)?;
                    Ok(header.step())
                })?;
                if let Some(mlen) = main_len {
                    if mlen.saturating_add(plen) > options.max_bytes {
                        return Err(Error::Limit(format!("checkpoint pair exceeds configured byte bound ({mlen} + {plen} > {})", options.max_bytes)));
                    }
                    check_newest_not_foreign(&path, &identity, options.max_bytes)?;
                }
            }
            ResumeMode::Newest => {
                let Some(mlen) = main_len else {
                    return Err(invalid(format!("checkpoint to resume does not exist: {}", path.display())));
                };
                fs::read_stream(&path, options.max_bytes, |r| Header::read(r)?.0.admits(&identity, &inputs, options.extend))?;
                if options.keep == 2
                    && let Some(plen) = prev_len
                {
                    // Not the one resumed: after an extension it still has the shorter length.
                    previous_step = kept_beside(&prev_path, &identity, options.max_bytes)?;
                    if mlen.saturating_add(plen) > options.max_bytes {
                        return Err(Error::Limit(format!("checkpoint pair exceeds configured byte bound ({mlen} + {plen} > {})", options.max_bytes)));
                    }
                }
            }
            ResumeMode::None => {
                if main_len.is_some() {
                    fs::read_stream(&path, options.max_bytes, |r| Header::read(r)?.0.admits(&identity, &inputs, false))?;
                    if !options.overwrite {
                        return Err(invalid(format!(
                            "checkpoint already exists at {}; pass `resume: true` to continue from it or `overwrite: true` to start over",
                            path.display()
                        )));
                    }
                }
                if prev_len.is_some() {
                    kept_beside(&prev_path, &identity, options.max_bytes)?;
                    if !options.overwrite && main_len.is_none() {
                        return Err(invalid(format!(
                            "previous checkpoint generation already exists at {}; pass `resume: \"previous\"` to continue from it or `overwrite: true` to start over",
                            prev_path.display()
                        )));
                    }
                }
            }
        }
        Ok(Self {
            path,
            identity,
            inputs,
            every: options.every,
            resume: options.resume,
            extend: options.extend,
            keep: options.keep,
            discard_newest: options.overwrite || options.resume == ResumeMode::Previous,
            stale_previous: options.resume == ResumeMode::None && prev_len.is_some(),
            max_bytes: options.max_bytes,
            last_step: None,
            has_previous: options.resume != ResumeMode::None && prev_len.is_some(),
            previous_step,
            resumed_from: None,
            checked_solver_bytes: None,
            extension: None,
        })
    }
    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn previous_path(&self) -> PathBuf {
        previous_path(&self.path)
    }
    pub fn keep(&self) -> u8 {
        self.keep
    }
}

/// When resuming `.prev`, refuse to silently overwrite an intact newest checkpoint at `path`
/// that belongs to another run. A missing or damaged newest file is allowed so recovery succeeds.
fn check_newest_not_foreign(path: &Path, identity: &RunIdentity, max_bytes: u64) -> Result<()> {
    let header = read_verified_header(path, max_bytes);
    match header {
        Ok(h) if !h.split.as_ref().map_or(h.full == identity.full, |s| s.base == identity.base) => Err(invalid(format!(
            "newest checkpoint at {} belongs to another model, geometry or solver settings; refusing to overwrite it while resuming `.prev`",
            path.display()
        ))),
        Ok(_) | Err(_) => Ok(()),
    }
}

/// Stream-read and verify a checkpoint's header and trailing SHA-256 checksum.
fn read_verified_header(path: &Path, max_bytes: u64) -> Result<Header> {
    fs::read_stream(path, max_bytes, |r| {
        let (header, mut hash) = Header::read(r)?;
        // Stream remaining bytes while retaining a 32-byte tail for the trailing SHA-256 digest.
        let mut tail = Vec::with_capacity(64 * 1024 + 32);
        let mut buf = [0u8; 64 * 1024];
        loop {
            let n = r.read(&mut buf).map_err(io)?;
            if n == 0 {
                break;
            }
            tail.extend_from_slice(&buf[..n]);
            if tail.len() > 32 {
                let feed = tail.len() - 32;
                hash.update(&tail[..feed]);
                tail.drain(..feed);
            }
        }
        if tail.len() != 32 {
            return Err(invalid("checkpoint state checksum is missing; the file is damaged"));
        }
        if <[u8; 32]>::from(hash.finalize()) != tail.as_slice() {
            return Err(invalid("checkpoint state checksum differs; the file is damaged"));
        }
        Ok(header)
    })
}

/// Check that the previous generation at `path`, beside the checkpoint used, is the same run's at
/// any length, so it may be replaced; its step, when its header holds one.
fn kept_beside(path: &Path, identity: &RunIdentity, max_bytes: u64) -> Result<Option<u64>> {
    let header = read_verified_header(path, max_bytes);
    match header {
        Ok(h) if h.split.as_ref().map_or(h.full == identity.full, |s| s.base == identity.base) => Ok(h.step()),
        Ok(_) => Err("it is a checkpoint of another model, geometry or solver settings".to_string()),
        Err(e) => Err(e.to_string()),
    }
    .map_err(|e| {
        invalid(format!("the previous generation at {} cannot be replaced: {e}; move it away or choose a new checkpoint path", path.display()))
    })
}

/// What a checkpoint file says of itself before the solver's state.
struct Header {
    full: [u8; 32],
    /// What `FCLBM001` does not hold: the identity without the length, the cap, the length and the
    /// step saved.
    split: Option<Split>,
}

struct Split {
    base: [u8; 32],
    max_steps: u64,
    steps: Option<u64>,
    end_time: Option<f64>,
    step: u64,
    inputs: Vec<u8>,
}

/// `inputs` is at most [`MAX_INPUTS`] long ([`describe`]); a longer one is left out.
fn header_bytes(id: &RunIdentity, inputs: &[u8], step: u64) -> Vec<u8> {
    let inputs: &[u8] = if inputs.len() > MAX_INPUTS { &[] } else { inputs };
    let mut bytes = Vec::with_capacity(HEADER + inputs.len());
    bytes.extend_from_slice(MAGIC);
    bytes.extend_from_slice(&id.full);
    bytes.extend_from_slice(&id.base);
    for v in [id.max_steps, id.steps.unwrap_or(0), id.end_time.map_or(0, f64::to_bits), step] {
        bytes.extend_from_slice(&v.to_le_bytes());
    }
    bytes.extend_from_slice(&(inputs.len() as u32).to_le_bytes());
    bytes.extend_from_slice(inputs);
    bytes
}

impl Header {
    /// The header at the start of `reader`, and the checksum begun with it: `FCLBM002`'s covers its
    /// header, whose length, cap and step nothing else checks; `FCLBM001`'s covers the state alone.
    fn read(reader: &mut dyn Read) -> Result<(Self, Sha256)> {
        fn take<const N: usize>(reader: &mut dyn Read, hash: &mut Sha256) -> Result<[u8; N]> {
            let mut bytes = [0u8; N];
            reader.read_exact(&mut bytes).map_err(io)?;
            hash.update(bytes);
            Ok(bytes)
        }
        let mut hash = Sha256::new();
        let magic = take::<8>(reader, &mut hash)?;
        if &magic == MAGIC_V1 {
            return Ok((Self { full: take(reader, &mut hash)?, split: None }, Sha256::new()));
        }
        if &magic != MAGIC {
            return Err(invalid("not a supported CPU-fluid checkpoint (format FCLBM001/FCLBM002)"));
        }
        let (full, base) = (take(reader, &mut hash)?, take(reader, &mut hash)?);
        let mut number = || take(reader, &mut hash).map(u64::from_le_bytes);
        let (max_steps, steps, end_time, step) = (number()?, number()?, number()?, number()?);
        let end_time = (end_time != 0).then(|| f64::from_bits(end_time));
        if end_time.is_some_and(|t| !(t > 0.0 && t.is_finite())) {
            return Err(invalid("checkpoint header contains an invalid end_time"));
        }
        let length = u32::from_le_bytes(take(reader, &mut hash)?) as usize;
        if length > MAX_INPUTS {
            return Err(invalid("checkpoint header is damaged"));
        }
        let mut inputs = vec![0u8; length];
        reader.read_exact(&mut inputs).map_err(io)?;
        hash.update(&inputs);
        Ok((Self { full, split: Some(Split { base, max_steps, steps: (steps != 0).then_some(steps), end_time, step, inputs }) }, hash))
    }

    /// The step saved, when the header holds it.
    fn step(&self) -> Option<u64> {
        self.split.as_ref().map(|s| s.step)
    }

    /// Check that the run `identity` describes may continue from this checkpoint: the same run, or
    /// with `extend` a longer one.
    fn admits(&self, identity: &RunIdentity, inputs: &[u8], extend: bool) -> Result<()> {
        let differs = || {
            let named = self.split.as_ref().and_then(|s| changed(&s.inputs, inputs)).map_or_else(String::new, |fields| format!(" ({fields})"));
            invalid(format!("checkpoint model, geometry or solver settings differ{named}; use the original inputs or choose a new checkpoint path"))
        };
        let Some(saved) = &self.split else {
            if extend {
                return Err(invalid(
                    "checkpoint format FCLBM001 cannot be extended; resume without `extend` at the original length or start a new checkpoint",
                ));
            }
            return if self.full == identity.full { Ok(()) } else { Err(differs()) };
        };
        if saved.base != identity.base {
            return Err(differs());
        }
        if !extend {
            if saved.max_steps != identity.max_steps {
                return Err(invalid(format!(
                    "checkpoint `max_steps` differs (saved {}, got {}); pass `extend: true` to raise it or use the original cap",
                    saved.max_steps, identity.max_steps
                )));
            }
            if self.full != identity.full {
                return Err(invalid(
                    "the checkpoint's run length (`end_time`/`steps`) or `time_step` differs; resume with `extend: true` to lengthen it, or use the original inputs",
                ));
            }
            return Ok(());
        }
        if identity.max_steps < saved.max_steps {
            return Err(invalid(format!("cannot lower `max_steps` on resume with `extend` (saved {}, got {})", saved.max_steps, identity.max_steps)));
        }
        if let (Some(old), Some(new)) = (saved.steps, identity.steps)
            && new < old
        {
            return Err(invalid(format!("cannot shorten `steps` on resume with `extend` (saved {old}, got {new})")));
        }
        if let (Some(old), Some(new)) = (saved.end_time, identity.end_time)
            && new < old
        {
            return Err(invalid(format!("cannot shorten `end_time` on resume with `extend` (saved {old}, got {new})")));
        }
        Ok(())
    }
}

struct HashWriter<'a> {
    inner: &'a mut dyn Write,
    hash: Sha256,
    bytes: u64,
    max: u64,
}
impl Write for HashWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let next = self.bytes.saturating_add(bytes.len() as u64);
        if next > self.max {
            return Err(std::io::Error::other("checkpoint exceeds its configured byte bound"));
        }
        self.inner.write_all(bytes)?;
        self.hash.update(bytes);
        self.bytes = next;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}
struct HashReader<'a> {
    inner: &'a mut dyn Read,
    hash: Sha256,
}
impl Read for HashReader<'_> {
    fn read(&mut self, bytes: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(bytes)?;
        self.hash.update(bytes.get(..n).unwrap_or_default());
        Ok(n)
    }
}

impl Store for CpuCheckpoint {
    fn checked_memory(&mut self, bytes: u64) {
        self.checked_solver_bytes = Some(bytes);
    }
    fn every(&self) -> u64 {
        self.every
    }
    fn extend(&self) -> bool {
        self.extend
    }
    fn extended(&mut self, info: fieldcraft_lbm::checkpoint::Extension) {
        self.extension = Some(info);
    }
    fn load(&mut self, restore: &mut dyn FnMut(&mut dyn Read) -> fieldcraft_lbm::Result<u64>) -> fieldcraft_lbm::Result<bool> {
        let source = match self.resume {
            ResumeMode::None => return Ok(false),
            ResumeMode::Newest => self.path.clone(),
            ResumeMode::Previous => self.previous_path(),
        };
        let extend = self.extend;
        let step = fs::read_stream(&source, self.max_bytes, |r| {
            let (header, hash) = Header::read(r)?;
            header.admits(&self.identity, &self.inputs, extend)?;
            let (step, hash) = {
                let mut reader = HashReader { inner: r, hash };
                let step = restore(&mut reader).map_err(|e| invalid(e.to_string()))?;
                (step, <[u8; 32]>::from(reader.hash.finalize()))
            };
            let mut saved = [0u8; 32];
            r.read_exact(&mut saved).map_err(io)?;
            if saved != hash {
                return Err(invalid("checkpoint state checksum differs; the file is damaged"));
            }
            let mut tail = [0u8; 1];
            if r.read(&mut tail).map_err(io)? != 0 {
                return Err(invalid("checkpoint has trailing bytes"));
            }
            if header.step().is_some_and(|s| s != step) {
                return Err(invalid("checkpoint header and state are at different steps"));
            }
            Ok(step)
        })
        .map_err(lbm)?;
        self.resumed_from = Some(step);
        match self.resume {
            ResumeMode::Previous => self.previous_step = Some(step),
            _ => self.last_step = Some(step),
        }
        self.resume = ResumeMode::None;
        Ok(true)
    }
    fn save(&mut self, step: u64, save: &mut dyn FnMut(&mut dyn Write) -> fieldcraft_lbm::Result<()>) -> fieldcraft_lbm::Result<()> {
        let prev_path = self.previous_path();
        let existing_main = fs::regular_file_len(&self.path).map_err(lbm)?;
        let should_rotate = self.keep == 2 && !self.discard_newest && existing_main.is_some();
        let prev_after = if should_rotate {
            existing_main.unwrap_or(0)
        } else if self.has_previous || self.stale_previous {
            fs::regular_file_len(&prev_path).map_err(lbm)?.unwrap_or(0)
        } else {
            0
        };
        let header = header_bytes(&self.identity, &self.inputs, step);
        let allowed = self.max_bytes.saturating_sub(prev_after);
        if allowed < header.len() as u64 + 32 {
            return Err(lbm(Error::Limit("checkpoint pair exceeds its configured byte bound".into())));
        }
        fs::write_output_stream_rotated(&self.path, should_rotate.then_some(prev_path.as_path()), |w| {
            w.write_all(&header).map_err(io)?;
            let hash = {
                let mut writer = HashWriter { inner: w, hash: Sha256::new_with_prefix(&header), bytes: header.len() as u64, max: allowed - 32 };
                save(&mut writer).map_err(|e| invalid(e.to_string()))?;
                <[u8; 32]>::from(writer.hash.finalize())
            };
            w.write_all(&hash).map_err(io)?;
            Ok(())
        })
        .map_err(lbm)?;
        if should_rotate {
            self.has_previous = true;
            self.previous_step = self.last_step;
            self.stale_previous = false;
        }
        if self.stale_previous && fs::remove(&prev_path).is_ok() {
            // Keep counting a stale .prev in the byte budget until removal actually succeeds.
            self.stale_previous = false;
        }
        self.discard_newest = false;
        self.last_step = Some(step);
        Ok(())
    }
}
