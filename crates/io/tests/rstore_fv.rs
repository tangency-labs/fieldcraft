//! The `fluid.fv` kind on the results store: a finite-volume result reads back equal to what was written, frames
//! streamed through the kind's layout read back as written, the dispatch round-trips it, and hostile stored or
//! written values are `Invalid`.

mod common;

use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, Reference, StopReason};
use fieldcraft_io::Error;
use fieldcraft_io::results::{Solved, SolvedRef};
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::{fv, kind_of, read_solved, write_solved};
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-fv";
/// Samples of every history in the test result.
const SAMPLES: usize = 4;

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// A frame over the test cells: velocity, pressure and vorticity by cell, scaled by `seed`.
fn frame(time: f64, n: usize, seed: f32) -> FvFrame {
    FvFrame {
        time,
        velocity: (0..n).map(|i| [seed + i as f32, 0.5 * i as f32, -seed]).collect(),
        pressure: (0..n).map(|i| 100.0 * seed + i as f32).collect(),
        vorticity: (0..n).map(|i| 0.25 - i as f32).collect(),
    }
}

/// A result with four cells, three frames, two force groups, two probes (one outside every cell), two monitors of
/// different lengths, wall cells, a reference, a normal and an unstable stop.
fn full() -> FvResult {
    let times = vec![0.0, 0.5, 1.0, 1.5];
    FvResult {
        step: "Flow".into(),
        cells: vec![3, 7, 9, 12],
        nodes: vec![1, 2, 4, 5, 8, 10, 11, 13],
        frames: vec![frame(0.0, 4, 1.0), frame(0.5, 4, 2.0), frame(1.0, 4, 3.0)],
        history: FvHistory {
            times: times.clone(),
            groups: vec![
                ForceGroup {
                    name: "Wall".into(),
                    about: [0.0, 0.0, 0.1],
                    forces: vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [0.5, -0.25, 0.0]],
                    moments: vec![[0.0, 0.0, 1.0]; SAMPLES],
                },
                ForceGroup {
                    name: "Inlet".into(),
                    about: [1.0, 2.0, 3.0],
                    forces: vec![[-1.0, 0.0, 0.0]; SAMPLES],
                    moments: vec![[0.0; 3]; SAMPLES],
                },
            ],
            probes: vec![
                ProbeHistory {
                    at: [1.0, 2.0, 3.0],
                    cell: Some(7),
                    velocity: vec![[0.25, 0.5, -0.75]; SAMPLES],
                    pressure: vec![1.5, -2.0, 0.0, 4.25],
                },
                ProbeHistory { at: [-5.0, 0.5, 9.0], cell: None, velocity: vec![[0.0; 3]; SAMPLES], pressure: vec![0.0; SAMPLES] },
            ],
        },
        reference: Some(Reference { density: 1.2, speed: 10.0, length: 1.0, depth: 0.5, drag: [1.0, 0.0, 0.0], lift: [0.0, 0.0, 1.0] }),
        stats: FvStats { cells: 4, steps: 3, dt: 1e-3, sound_speed: 340.0, mach: 0.03, line_bound: 1.5, sweeps: 4, backend: "cpu".into() },
        monitors: vec![
            MonitorSeries { id: "drag".into(), times: times.clone(), values: vec![1.0, 2.0, 1.5, 1.25] },
            MonitorSeries { id: "residual".into(), times: vec![0.5, 1.0], values: vec![1e-3, 2e-4] },
        ],
        warnings: vec!["a note".into()],
        stop: StopReason::Unstable { step: 3, detail: "pressure diverged".into() },
        normal: Some([0.0, 1.0, 0.0]),
        wall_cells: vec![3, 9],
    }
}

/// A result with no cells, no frame, no history and no optional part.
fn minimal() -> FvResult {
    FvResult {
        step: "Empty".into(),
        cells: Vec::new(),
        nodes: Vec::new(),
        frames: Vec::new(),
        history: FvHistory { times: Vec::new(), groups: Vec::new(), probes: Vec::new() },
        reference: None,
        stats: FvStats { cells: 0, steps: 0, dt: 1e-3, sound_speed: 340.0, mach: 0.0, line_bound: 1.0, sweeps: 0, backend: "cpu".into() },
        monitors: Vec::new(),
        warnings: Vec::new(),
        stop: StopReason::Completed {},
        normal: None,
        wall_cells: Vec::new(),
    }
}

/// Writes a result as one committed step.
fn stored(r: &FvResult) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, sets) = fv::write(&mut store, &mut w, r, Encoding::LOSSLESS)?;
    let counts: Vec<(&str, u64)> = sets.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(&mut store, &head, &counts)?;
    Ok(store)
}

fn round_trip(r: &FvResult) -> Result<FvResult, Error> {
    let store = stored(r)?;
    fv::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

/// Replaces the array at `path` (relative to the step) with `edit` applied to its bytes; the row count follows from
/// the bytes left, one row being the bytes of the array's first dimension.
fn rewrite(store: &mut MemoryStore, path: &str, edit: impl FnOnce(&mut Vec<u8>, usize)) -> Result<(), Error> {
    let at = key(STEP)?;
    let at = path.split('/').try_fold(at, |k, segment| k.join(segment))?;
    let (mut meta, mut data) = {
        let array = Array::open(&*store, &at)?;
        let meta = array.meta().clone();
        let rows = meta.shape.first().copied().unwrap_or(0);
        let data = array.read_rows(0..rows, BUDGET)?;
        (meta, data)
    };
    let rows = meta.shape.first().copied().unwrap_or(0);
    let row_bytes = data.len().checked_div(rows as usize).unwrap_or(0);
    edit(&mut data, row_bytes);
    if let Some(first) = meta.shape.first_mut() {
        *first = data.len().checked_div(row_bytes).unwrap_or(0) as u64;
    }
    write_array(store, &at, &meta, &data)
}

fn is_invalid<T>(result: Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

/// Every member of a full result reads back equal: the frames, the histories, the probes, the monitors, the wall
/// cells and the head.
#[test]
fn full_result_round_trip() -> Result<(), Error> {
    let r = full();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// A result with no cell, frame, history or monitor reads back equal.
#[test]
fn minimal_result_round_trip() -> Result<(), Error> {
    let r = minimal();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// Frames streamed through `declare_frames` and `push_frames` after the head is written read back as one result.
#[test]
fn streamed_frames_read_back_as_written() -> Result<(), Error> {
    let want = full();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let mut without = want.clone();
    without.frames.clear();
    let (head, sets) = fv::write(&mut store, &mut w, &without, Encoding::LOSSLESS)?;
    assert!(sets.is_empty());
    let mut set = w.frames(&mut store, "frames", "time", want.frames.len() as u64)?;
    fv::declare_frames(&mut store, &mut set, Encoding::LOSSLESS)?;
    fv::push_frames(&mut store, &mut set, &want.frames)?;
    let count = set.finish(&mut store)?;
    w.commit(&mut store, &head, &[("frames", count)])?;
    assert_eq!(fv::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)?, want);
    Ok(())
}

/// The dispatch names a finite-volume result `fluid.fv` and reads it back equal through `write_solved` and
/// `read_solved`.
#[test]
fn the_dispatch_round_trips_a_finite_volume_result() -> Result<(), Error> {
    let want = full();
    let kind = kind_of(SolvedRef::FluidFv(&want));
    assert_eq!(kind, fv::KIND);
    let mut store = MemoryStore::new(BUDGET);
    let written = write_solved(&mut store, key(STEP)?, SolvedRef::FluidFv(&want), kind, Encoding::LOSSLESS)?;
    assert_eq!((written.kind, written.schema), (fv::KIND, fv::SCHEMA));
    let back = read_solved(&store, key(STEP)?, written.kind, written.schema, &ReadBudget::new(BUDGET))?;
    assert_eq!(back, Solved::FluidFv(Box::new(want)));
    Ok(())
}

/// A wall cell that is not one of the result's cells is refused at write.
#[test]
fn wall_cell_outside_the_cells_is_refused_at_write() {
    let mut r = full();
    r.wall_cells = vec![5];
    assert!(is_invalid(stored(&r)));
}

/// A probe whose velocity series is shorter than the history times is refused at write.
#[test]
fn probe_series_shorter_than_times_is_refused_at_write() {
    let mut r = full();
    r.history.probes[0].velocity.pop();
    assert!(is_invalid(stored(&r)));
}

/// Non-finite stats and slab normal read back bit for bit (the reference is checked finite).
#[test]
fn non_finite_stats_and_normal_read_back_bit_for_bit() {
    let [payload, signalling, up, down] = common::ODD;
    let mut r = full();
    (r.stats.dt, r.stats.sound_speed, r.stats.mach, r.stats.line_bound) = (payload, signalling, up, down);
    r.normal = Some([payload, up, signalling]);
    common::assert_bit_exact(SolvedRef::FluidFv(&r));
}

/// A velocity array that lost its last frame is `Invalid` at read: the committed frames no longer fit it.
#[test]
fn frame_field_missing_its_last_frame_is_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "frames/velocity", |data, row_bytes| data.truncate(data.len() - row_bytes))?;
    assert!(is_invalid(fv::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// A probe series whose stored values lost their last sample is `Invalid` at read.
#[test]
fn probe_values_missing_a_sample_are_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "tables/probes/velocity_values", |data, row_bytes| data.truncate(data.len() - row_bytes))?;
    assert!(is_invalid(fv::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    for r in [full(), minimal()] {
        common::assert_bit_exact(SolvedRef::FluidFv(&r));
    }
}
