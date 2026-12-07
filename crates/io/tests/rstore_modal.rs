//! The `frequency`, `buckling` and `cavity` kinds on the results store: every member of a result reads back equal to
//! what was written.

mod common;

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::{cavity, modal};
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_solver::analysis::{FrequencyResult, Mode, Stats};
use fieldcraft_solver::buckle::{Buckling, BucklingResult};
use fieldcraft_solver::cavity::{CavityMode, CavityResult};
use serde_json::{Value, json};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-modal";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// One mode over `nodes` nodes and `points` reference points, with a rotation when `rotation` is set.
fn mode(eigenvalue: f64, nodes: usize, seed: f64, rotation: bool, points: usize) -> Mode {
    Mode {
        eigenvalue,
        frequency: seed * 2.0,
        shape: (0..nodes).map(|i| [seed + i as f64, -(i as f64) * 0.5, 1e-9 * seed]).collect(),
        rotation: if rotation { (0..nodes).map(|i| [0.1 * seed, i as f64, -0.0]).collect() } else { Vec::new() },
        participation: [seed, 0.0, -seed],
        effective_mass: [1.0 / 3.0, seed * 1e-12, 0.5],
        point_shape: (0..points).map(|i| [seed, i as f64, 0.25, -1.0, 0.0, 1e3 * seed]).collect(),
        rotation_participation: [0.0, seed, 0.0],
        rotation_effective_mass: [0.1, 0.2, 0.3],
    }
}

/// Three modes over three nodes: rotation in the first and third, point shapes for two reference points.
fn frequency() -> FrequencyResult {
    FrequencyResult {
        step: "Frequency".into(),
        nodes: vec![1, 2, 5],
        reference_points: vec![("tip".into(), 5), ("base".into(), 1)],
        modes: vec![mode(12.5, 3, 1.0, true, 2), mode(40.25, 3, 2.0, false, 2), mode(77.0, 3, 3.0, true, 0)],
        total_mass: 12.5,
        stats: Stats { dofs: 9, equations: 8, factor_entries: 20, lanczos_vectors: 3 },
        warnings: vec!["first".into(), "second ünïcode".into()],
        total_mass_axis: [0.0, 0.0, 12.5],
        center_of_mass: [1.0, 2.0, 3.0],
        total_inertia: [1.0, 2.0, 3.0],
    }
}

/// A frequency result with no mode: no frame set, no table.
fn frequency_no_modes() -> FrequencyResult {
    FrequencyResult {
        step: "Frequency".into(),
        nodes: vec![4, 9],
        reference_points: Vec::new(),
        modes: Vec::new(),
        total_mass: 0.0,
        stats: Stats::default(),
        warnings: Vec::new(),
        total_mass_axis: [0.0; 3],
        center_of_mass: [0.0; 3],
        total_inertia: [0.0; 3],
    }
}

/// A buckling result with its shift and the count below it.
fn buckling() -> BucklingResult {
    BucklingResult {
        step: "Buckle".into(),
        nodes: vec![1, 2, 5],
        reference_points: vec![("tip".into(), 5)],
        modes: vec![mode(1.0, 3, 1.0, false, 1), mode(2.0, 3, 2.0, true, 1)],
        stats: Stats { dofs: 9, equations: 8, factor_entries: 11, lanczos_vectors: 0 },
        warnings: vec!["w".into()],
        found: Buckling { negative: vec![-1.5, -0.25], shift: Some(0.5), below_shift: Some(1) },
    }
}

/// A buckling result without a shift.
fn buckling_no_shift() -> BucklingResult {
    BucklingResult {
        step: "Buckle".into(),
        nodes: vec![1, 2, 5],
        reference_points: Vec::new(),
        modes: vec![mode(3.0, 3, 1.5, false, 0)],
        stats: Stats::default(),
        warnings: Vec::new(),
        found: Buckling { negative: vec![-2.0], shift: None, below_shift: None },
    }
}

/// A cavity result with two modes; their quality is not stored, so it is absent in both.
fn cavity() -> CavityResult {
    let field = |seed: f64| vec![[seed, 0.0, -seed], [1.0 / 3.0, seed, 0.5], [0.0, -0.0, 1e-12]];
    CavityResult {
        step: "Cavity".into(),
        nodes: vec![3, 4, 8],
        modes: vec![CavityMode { frequency: 1.0, field: field(1.0), quality: None }, CavityMode { frequency: 2.5, field: field(2.0), quality: None }],
        order: 2,
        null_space: 4,
        stats: Stats { dofs: 9, equations: 6, factor_entries: 12, lanczos_vectors: 2 },
        warnings: vec!["cavity warning".into()],
    }
}

/// Writes a frequency result as one committed step.
fn stored_frequency(r: &FrequencyResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = modal::write_frequency(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn stored_buckling(r: &BucklingResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = modal::write_buckling(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn stored_cavity(r: &CavityResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = cavity::write(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn commit(store: &mut MemoryStore, w: &mut StepWriter, head: &Value, frames: &[(String, u64)]) -> Result<(), Error> {
    let counts: Vec<(&str, u64)> = frames.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(store, head, &counts)
}

fn round_trip_frequency(r: &FrequencyResult) -> Result<FrequencyResult, Error> {
    let store = stored_frequency(r, Encoding::LOSSLESS)?;
    modal::read_frequency(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

fn round_trip_buckling(r: &BucklingResult) -> Result<BucklingResult, Error> {
    let store = stored_buckling(r, Encoding::LOSSLESS)?;
    modal::read_buckling(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

fn round_trip_cavity(r: &CavityResult) -> Result<CavityResult, Error> {
    let store = stored_cavity(r, Encoding::LOSSLESS)?;
    cavity::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

/// Replaces the array at `path` (relative to the step) with `edit` applied to its bytes; `edit` gets the bytes and
/// one row's byte count, and the row count follows from the bytes left.
fn rewrite(store: &mut MemoryStore, path: &str, edit: impl FnOnce(&mut Vec<u8>, usize)) -> Result<(), Error> {
    let at = key(STEP)?.join(path)?;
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

fn drop_last_row(data: &mut Vec<u8>, row_bytes: usize) {
    let keep = data.len().saturating_sub(row_bytes);
    data.truncate(keep);
}

fn invalid<T: std::fmt::Debug>(result: &Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

/// Three modes, rotation in two, point shapes for the two reference points, reads back equal.
#[test]
fn frequency_round_trip() -> Result<(), Error> {
    let r = frequency();
    assert_eq!(round_trip_frequency(&r)?, r);
    Ok(())
}

/// A frequency result with no mode writes no frame set and reads back equal.
#[test]
fn frequency_without_modes_round_trip() -> Result<(), Error> {
    let r = frequency_no_modes();
    assert_eq!(round_trip_frequency(&r)?, r);
    Ok(())
}

/// A buckling result with its shift and the count below it reads back equal.
#[test]
fn buckling_round_trip() -> Result<(), Error> {
    let r = buckling();
    assert_eq!(round_trip_buckling(&r)?, r);
    Ok(())
}

/// A buckling result without a shift reads back equal.
#[test]
fn buckling_without_shift_round_trip() -> Result<(), Error> {
    let r = buckling_no_shift();
    assert_eq!(round_trip_buckling(&r)?, r);
    Ok(())
}

/// A cavity result with two modes reads back equal, the quality not stored.
#[test]
fn cavity_round_trip() -> Result<(), Error> {
    let r = cavity();
    let back = round_trip_cavity(&r)?;
    assert_eq!(back, r);
    assert!(back.modes.iter().all(|m| m.quality.is_none()));
    Ok(())
}

/// Non-finite frequency totals, buckling factors and shift read back bit for bit.
#[test]
fn non_finite_totals_factors_and_shift_read_back_bit_for_bit() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let [payload, signalling, up, down] = common::ODD;
    let mut f = frequency();
    (f.total_mass, f.total_mass_axis, f.center_of_mass, f.total_inertia) = (payload, [up, down, 0.0], [signalling; 3], [payload, 1.0, up]);
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Frequency(f)));
    let mut b = buckling();
    b.found.negative = vec![down, payload];
    b.found.shift = Some(signalling);
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Buckling(b)));
}

/// A shape truncated by one frame is refused with `Invalid`.
#[test]
fn truncated_shape_is_refused() -> Result<(), Error> {
    let mut store = stored_frequency(&frequency(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "modes/shape", drop_last_row)?;
    let result = round_trip_read(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A rotation truncated by one frame is refused with `Invalid`.
#[test]
fn truncated_rotation_is_refused() -> Result<(), Error> {
    let mut store = stored_frequency(&frequency(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "modes/rotation", drop_last_row)?;
    let result = round_trip_read(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A modes table shorter than the frame set is refused with `Invalid`.
#[test]
fn modes_table_shorter_than_set_is_refused() -> Result<(), Error> {
    let mut store = stored_frequency(&frequency(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/modes/eigenvalue", drop_last_row)?;
    let result = round_trip_read(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// Each modes column, the point shape offsets and the reference point labels, truncated by one row, are refused.
#[test]
fn truncated_table_members_are_refused() -> Result<(), Error> {
    let paths = [
        "tables/modes/frequency",
        "tables/modes/participation",
        "tables/modes/rotation_present",
        "tables/modes/point_shape_offsets",
        "tables/reference_points/label",
    ];
    for path in paths {
        let mut store = stored_frequency(&frequency(), Encoding::LOSSLESS)?;
        rewrite(&mut store, path, drop_last_row)?;
        let result = round_trip_read(&store);
        assert!(invalid(&result), "{path} truncated by one row: {result:?}");
    }
    Ok(())
}

/// A head member of the wrong type is refused.
#[test]
fn head_of_wrong_type_is_refused() -> Result<(), Error> {
    let r = frequency();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = modal::write_frequency(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    if let Some(object) = head.as_object_mut() {
        object.insert("stats".into(), json!("heavy"));
    }
    commit(&mut store, &mut w, &head, &frames)?;
    let result = round_trip_read(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A cavity field truncated by one frame, and a head of the wrong type, are refused.
#[test]
fn cavity_hostile_inputs_are_refused() -> Result<(), Error> {
    let mut store = stored_cavity(&cavity(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "modes/field", drop_last_row)?;
    let result = cavity::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?);
    assert!(invalid(&result), "{result:?}");

    let mut store = stored_cavity(&cavity(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/modes/frequency", drop_last_row)?;
    let result = cavity::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?);
    assert!(invalid(&result), "{result:?}");

    let r = cavity();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = cavity::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    if let Some(object) = head.as_object_mut() {
        object.insert("order".into(), json!("two"));
    }
    commit(&mut store, &mut w, &head, &frames)?;
    let result = cavity::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// Reads the frequency result of a store (the hostile tests' reader).
fn round_trip_read(store: &MemoryStore) -> Result<FrequencyResult, Error> {
    modal::read_frequency(&StepReader::open(store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let all = [
        StepResult::Frequency(frequency()),
        StepResult::Frequency(frequency_no_modes()),
        StepResult::Buckling(buckling()),
        StepResult::Buckling(buckling_no_shift()),
        StepResult::Cavity(cavity()),
    ];
    for r in &all {
        common::assert_bit_exact(SolvedRef::Implicit(r));
    }
}
