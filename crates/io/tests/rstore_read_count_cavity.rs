//! A cavity's mode frames are read with each of their chunks fetched once: 64 modes in one chunk come back from one
//! store fetch of that chunk.

use std::cell::Cell;

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::cavity;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore, ReadStore};
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::cavity::{CavityMode, CavityResult};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-cavity-read-count";
const MODES: usize = 64;
const NODES: usize = 4;
/// The one chunk of `modes/field` holds all the mode frames.
const FIELD_CHUNKS: u64 = 1;

/// Counts the fetches of the chunks of `modes/field`, the chunk keys (not their metadata) of the store it wraps.
struct Counting<'a> {
    inner: &'a MemoryStore,
    chunk_fetches: Cell<u64>,
}

impl ReadStore for Counting<'_> {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>, Error> {
        let path = key.as_str();
        if path.contains("modes/field/") && !path.ends_with("zarr.json") {
            self.chunk_fetches.set(self.chunk_fetches.get() + 1);
        }
        self.inner.get(key, max)
    }

    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>, Error> {
        self.inner.get_range(key, offset, len)
    }

    fn len(&self, key: &Key) -> Result<Option<u64>, Error> {
        self.inner.len(key)
    }

    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>, Error> {
        self.inner.list_dir(prefix)
    }
}

/// A cavity result of `MODES` modes over `NODES` nodes.
fn run() -> CavityResult {
    let modes = (0..MODES)
        .map(|k| CavityMode { frequency: 1.0e9 + k as f64, field: (0..NODES).map(|n| [k as f64, n as f64, 0.5]).collect(), quality: None })
        .collect();
    CavityResult {
        step: "CavityReadCount".into(),
        nodes: (1..=NODES as u32).collect(),
        modes,
        order: 1,
        null_space: 0,
        stats: Stats::default(),
        warnings: Vec::new(),
    }
}

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// Writes `run()` as one committed step.
fn stored() -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = cavity::write(&mut store, &mut w, &run(), Encoding::LOSSLESS)?;
    let committed: Vec<(&str, u64)> = frames.iter().map(|(set, count)| (set.as_str(), *count)).collect();
    w.commit(&mut store, &head, &committed)?;
    Ok(store)
}

#[test]
fn a_cavity_mode_set_fetches_each_chunk_once() -> Result<(), Error> {
    let store = stored()?;
    let counting = Counting { inner: &store, chunk_fetches: Cell::new(0) };
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(&counting, key(STEP)?, &budget)?;
    let back = cavity::read(&reader)?;
    assert_eq!(back.modes.len(), MODES);
    assert!(back.modes.iter().enumerate().all(|(k, m)| m.field.len() == NODES && m.field[0][0] == k as f64));
    assert_eq!(counting.chunk_fetches.get(), FIELD_CHUNKS);
    Ok(())
}
