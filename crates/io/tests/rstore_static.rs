//! The `static` kind on the results store: every member of a linear static result reads back equal to what was written.

mod common;

use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::element::PointStress;
use fieldcraft_fem::pipe::PipeStress;
use fieldcraft_fem::shell::ShellStress;
use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::static_;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_model::ElementKind;
use fieldcraft_solver::analysis::{BeamResult, ElementStress, PointResult, ShellResult, StaticResult, Stats};
use serde_json::json;

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-static";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

fn point(seed: f64) -> PointStress {
    PointStress { xyz: [seed, seed + 0.5, -seed], strain: [seed * 1e-3; 6], stress: [seed * 2.0, -seed, 0.25, 1e-12, 0.0, seed] }
}

fn axes(seed: f64) -> [[f64; 3]; 3] {
    [[seed, 0.0, 0.0], [0.0, seed, 0.0], [0.0, 0.0, seed]]
}

/// Every member filled: 3 nodes, 2 solid elements with 2 points each, a shell, two beams (one with a pipe), two
/// reference points, a temperature field and two warnings.
fn full() -> StaticResult {
    let shell = ShellResult {
        label: 20,
        kind: ElementKind::Quad4,
        stress: ShellStress {
            axes: axes(1.5),
            forces: vec![[1.0; 8], [2.0, -2.0, 0.0, 0.0, 0.5, 0.25, -1.0, 7.0]],
            node_axes: vec![axes(2.5), axes(-0.5)],
            bottom: vec![[0.1; 6], [0.2; 6]],
            middle: vec![[0.3; 6], [0.4; 6]],
            top: vec![[0.5; 6], [0.6; 6]],
        },
    };
    let beam_forces = |seed: f64| BeamForces { axes: [axes(seed), axes(seed + 1.0)], ends: [[seed; 6], [-seed; 6]] };
    let beams = vec![
        BeamResult {
            label: 30,
            kind: ElementKind::Beam2,
            forces: beam_forces(0.5),
            pipe: Some(PipeStress { radial: [1.0, 2.0], hoop: [3.0, 4.0], axial: [5.0, 6.0] }),
        },
        BeamResult { label: 31, kind: ElementKind::Beam3, forces: beam_forces(2.0), pipe: None },
    ];
    StaticResult {
        step: "Static".into(),
        nodes: vec![1, 2, 5],
        displacement: vec![[0.1, -0.2, 0.3], [1.5, 0.0, -2.25], [1e-9, 3.0, -0.0]],
        rotation: vec![[0.01, 0.02, 0.03], [0.0; 3], [-0.5, 0.5, 0.0]],
        reaction: vec![[1.0, 0.0, 0.0], [0.0; 3], [0.0, -2.5, 4.0]],
        reaction_moment: vec![[0.0; 3], [0.0; 3], [0.0, 0.0, 1.5]],
        stress: vec![[1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [0.5; 6], [-1.0; 6]],
        von_mises: vec![1.0, 2.0, 3.5],
        elements: vec![
            ElementStress {
                label: 10,
                kind: ElementKind::Hex8,
                points: vec![point(1.0), point(2.0)],
                nodal: vec![[1.0; 6], [2.0; 6]],
                plastic_strain: vec![],
            },
            ElementStress {
                label: 11,
                kind: ElementKind::Tet10,
                points: vec![point(3.0), point(4.0)],
                nodal: vec![[3.0; 6]],
                plastic_strain: vec![0.5],
            },
        ],
        shells: vec![shell],
        beams,
        reference_points: vec![
            PointResult { name: "tip".into(), label: 5, displacement: [0.0, 0.0, -1.0, 0.0, 0.0, 0.25], reaction: [0.0; 6] },
            PointResult { name: "base".into(), label: 1, displacement: [0.0; 6], reaction: [1.0, -1.0, 2.0, 0.0, 0.0, 3.0] },
        ],
        applied_total: [0.0, 0.0, -10.0],
        reaction_total: [0.0, 0.0, 10.0],
        stats: Stats { dofs: 9, equations: 8, factor_entries: 20, lanczos_vectors: 0 },
        warnings: vec!["first".into(), "second ünïcode".into()],
        table_ranges: Vec::new(),
        temperature: Some(vec![20.0, 21.5, 22.25]),
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: vec![0.0, 1.5e-3, 2.25e-3],
    }
}

/// Only the members a static solve always writes: nodes, displacement, the totals and the stats.
fn bare() -> StaticResult {
    StaticResult {
        step: "Static".into(),
        nodes: vec![4, 9],
        displacement: vec![[0.0; 3], [1.0, 2.0, 3.0]],
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: Vec::new(),
        von_mises: Vec::new(),
        elements: Vec::new(),
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [0.0; 3],
        reaction_total: [0.0; 3],
        stats: Stats::default(),
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    }
}

/// Writes `r` as one committed step and reads it back; the store is returned for the hostile tests.
fn stored(r: &StaticResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = static_::write(&mut store, &mut w, r, enc)?;
    assert!(frames.is_empty(), "a linear static step has no frame set");
    w.commit(&mut store, &head, &[])?;
    Ok(store)
}

fn read_back(store: &MemoryStore) -> Result<StaticResult, Error> {
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(store, key(STEP)?, &budget)?;
    static_::read(&reader)
}

fn round_trip(r: &StaticResult) -> Result<StaticResult, Error> {
    read_back(&stored(r, Encoding::LOSSLESS)?)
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

/// Every array of the full fixture, by its path under the step.
const ARRAYS: &[&str] = &[
    "nodes",
    "displacement",
    "rotation",
    "supports/reacted_force",
    "reaction",
    "supports/reacted_moment",
    "reaction_moment",
    "stress",
    "von_mises",
    "temperature",
    "warnings_offsets",
    "warnings_values",
    "tables/elements/label",
    "tables/elements/kind_offsets",
    "tables/elements/kind_values",
    "tables/elements/points_offsets",
    "tables/elements/points_values",
    "tables/elements/nodal_offsets",
    "tables/elements/nodal_values",
    "tables/elements/plastic_strain_offsets",
    "tables/elements/plastic_strain_values",
    "tables/shells/label",
    "tables/shells/kind_offsets",
    "tables/shells/kind_values",
    "tables/shells/axes",
    "tables/shells/forces_offsets",
    "tables/shells/forces_values",
    "tables/shells/node_axes_offsets",
    "tables/shells/node_axes_values",
    "tables/shells/bottom_offsets",
    "tables/shells/bottom_values",
    "tables/shells/middle_offsets",
    "tables/shells/middle_values",
    "tables/shells/top_offsets",
    "tables/shells/top_values",
    "tables/beams/label",
    "tables/beams/kind_offsets",
    "tables/beams/kind_values",
    "tables/beams/first_axes",
    "tables/beams/second_axes",
    "tables/beams/ends",
    "tables/beams/pipe_present",
    "tables/beams/pipe",
    "tables/reference_points/name_offsets",
    "tables/reference_points/name_values",
    "tables/reference_points/label",
    "tables/reference_points/displacement",
    "tables/reference_points/reaction",
];

fn invalid<T: std::fmt::Debug>(result: &Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

/// Every member of the full result is written and read back, equal bit for bit.
#[test]
fn round_trip_full() -> Result<(), Error> {
    let r = full();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// A flat shell has no axes at its nodes: the array is absent, as in a store written before it, and reads back empty.
#[test]
fn a_flat_shell_stores_no_node_axes() -> Result<(), Error> {
    let mut r = full();
    r.shells[0].stress.node_axes.clear();
    let store = stored(&r, Encoding::LOSSLESS)?;
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(reader.ragged_f64("tables/shells/node_axes", 9)?, (vec![], vec![]));
    assert_eq!(static_::read(&reader)?, r);
    Ok(())
}

/// Rotation, stress and von Mises empty; one non-zero reaction row is the only support row and the rest read back as zeros.
#[test]
fn round_trip_sparse() -> Result<(), Error> {
    let mut r = bare();
    r.reaction = vec![[0.0; 3], [0.0, 3.0, 0.0]];
    let store = stored(&r, Encoding::LOSSLESS)?;
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(reader.support("reacted_force")?, vec![1]);
    assert_eq!(static_::read(&reader)?, r);
    Ok(())
}

/// An all-zero reaction keeps its support with no rows and reads back as n zero rows.
#[test]
fn all_zero_reaction() -> Result<(), Error> {
    let mut r = bare();
    r.reaction = vec![[0.0; 3]; 2];
    r.reaction_moment = vec![[0.0; 3]; 2];
    let back = round_trip(&r)?;
    assert_eq!(back.reaction, vec![[0.0; 3]; 2]);
    assert_eq!(back, r);
    Ok(())
}

/// Single precision stores every node field as float32: each value is its float32 rounding, and the tables are exact.
#[test]
fn single_precision() -> Result<(), Error> {
    let r = full();
    let single = Encoding { single: true, ..Encoding::LOSSLESS };
    let back = read_back(&stored(&r, single)?)?;
    let round = |v: f64| f64::from(v as f32);
    let round3 = |v: &[[f64; 3]]| v.iter().map(|a| a.map(round)).collect::<Vec<_>>();
    let mut expected = r.clone();
    expected.displacement = round3(&r.displacement);
    expected.rotation = round3(&r.rotation);
    expected.reaction = round3(&r.reaction);
    expected.reaction_moment = round3(&r.reaction_moment);
    expected.stress = r.stress.iter().map(|s| s.map(round)).collect();
    expected.von_mises = r.von_mises.iter().copied().map(round).collect();
    expected.temperature = r.temperature.as_ref().map(|t| t.iter().copied().map(round).collect());
    expected.plastic_strain = r.plastic_strain.iter().copied().map(round).collect();
    assert_eq!(back, expected);
    Ok(())
}

/// An empty result, with every optional member absent, round-trips.
#[test]
fn empty_optional_members() -> Result<(), Error> {
    let r = bare();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// Each array of the full result, truncated by one row, is refused with `Invalid`.
#[test]
fn truncated_arrays_are_refused() -> Result<(), Error> {
    for path in ARRAYS {
        let mut store = stored(&full(), Encoding::LOSSLESS)?;
        rewrite(&mut store, path, |data, row_bytes| {
            let keep = data.len().saturating_sub(row_bytes);
            data.truncate(keep);
        })?;
        let result = read_back(&store);
        assert!(invalid(&result), "{path} truncated by one row: {result:?}");
    }
    Ok(())
}

/// Node labels that do not ascend are refused.
#[test]
fn nodes_not_ascending_are_refused() -> Result<(), Error> {
    let mut store = stored(&full(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "nodes", |data, row_bytes| {
        *data = data.chunks(row_bytes).rev().flat_map(|c| c.iter().copied()).collect();
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A reaction support row beyond the node count is refused.
#[test]
fn support_row_out_of_range_is_refused() -> Result<(), Error> {
    let mut store = stored(&full(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "supports/reacted_force", |data, _| {
        if let Some(last) = data.last_chunk_mut::<4>() {
            *last = 99u32.to_le_bytes();
        }
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// An unknown element kind name is refused.
#[test]
fn unknown_element_kind_is_refused() -> Result<(), Error> {
    let mut store = stored(&full(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/elements/kind_values", |data, _| {
        for byte in data.iter_mut() {
            *byte = b'x';
        }
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A head member of the wrong type (`stats` as text) is refused.
#[test]
fn head_of_wrong_type_is_refused() -> Result<(), Error> {
    let r = full();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, _) = static_::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    if let Some(object) = head.as_object_mut() {
        object.insert("stats".into(), json!("many"));
    }
    w.commit(&mut store, &head, &[])?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// Non-finite totals read back bit for bit.
#[test]
fn non_finite_totals_read_back_bit_for_bit() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let [payload, signalling, up, down] = common::ODD;
    let mut r = full();
    r.applied_total = [payload, up, down];
    r.reaction_total = [signalling, 0.0, payload];
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Static(r)));
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    for r in [full(), bare()] {
        common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Static(r)));
    }
}
