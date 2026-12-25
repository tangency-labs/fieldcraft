//! A frame set is read with each of its chunks fetched once: an explicit run's displacement frames, 64 in one chunk,
//! come back from one store fetch of that chunk.

use std::cell::Cell;

use fieldcraft_explicit::{Energies, ExplicitResult, Frame, History};
use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::explicit;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore, ReadStore};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-read-count";
const FRAMES: usize = 64;
const NODES: usize = 4;
/// The one chunk of `frames/displacement` holds all the frames: the frame count is below the chunk's frame budget.
const DISPLACEMENT_CHUNKS: u64 = 1;

/// Counts the fetches of the chunks of `frames/displacement`, the chunk keys (not its metadata) of the store it wraps.
struct Counting<'a> {
    inner: &'a MemoryStore,
    chunk_fetches: Cell<u64>,
}

impl ReadStore for Counting<'_> {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>, Error> {
        let path = key.as_str();
        if path.contains("frames/displacement/") && !path.ends_with("zarr.json") {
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

/// A run of `FRAMES` frames of `NODES` nodes of displacement, two elements, no other part.
fn run() -> ExplicitResult {
    let frames = (0..FRAMES)
        .map(|k| Frame {
            time: k as f64,
            displacement: (0..NODES).map(|n| [k as f64, n as f64, 0.0]).collect(),
            velocity: Vec::new(),
            stress: Vec::new(),
            strain: Vec::new(),
            plastic_strain: Vec::new(),
            damage: Vec::new(),
            temperature: Vec::new(),
            failed: Vec::new(),
            rotation: Vec::new(),
            angular_velocity: Vec::new(),
            beams: Vec::new(),
            shells: Vec::new(),
            reference_points: Vec::new(),
        })
        .collect();
    ExplicitResult {
        step: "ReadCount".into(),
        nodes: (1..=NODES as u32).collect(),
        elements: Vec::new(),
        frames,
        history: History::default(),
        controlling: Vec::new(),
        initial_increment: 0.0,
        increments: FRAMES as u64,
        time: FRAMES as f64,
        completed: true,
        total_mass: 0.0,
        energy: Energies::default(),
        initial_kinetic: 0.0,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        reference_points: Vec::new(),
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
    let (head, frames) = explicit::write(&mut store, &mut w, &run(), Encoding::LOSSLESS)?;
    let committed: Vec<(&str, u64)> = frames.iter().map(|(set, count)| (set.as_str(), *count)).collect();
    w.commit(&mut store, &head, &committed)?;
    Ok(store)
}

#[test]
fn a_frame_set_fetches_each_chunk_once() -> Result<(), Error> {
    let store = stored()?;
    let counting = Counting { inner: &store, chunk_fetches: Cell::new(0) };
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(&counting, key(STEP)?, &budget)?;
    let back = explicit::read(&reader)?;
    assert_eq!(back.frames.len(), FRAMES);
    assert!(back.frames.iter().enumerate().all(|(k, f)| f.displacement.len() == NODES && f.displacement[0][0] == k as f64));
    assert_eq!(counting.chunk_fetches.get(), DISPLACEMENT_CHUNKS);
    Ok(())
}
