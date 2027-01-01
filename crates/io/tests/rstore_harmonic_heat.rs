//! The `harmonic`, `heat` and `magnetostatic` kinds on the results store: every member of a result reads back equal
//! to what was written.

mod common;

use fieldcraft_fem::heat::PointFlux;
use fieldcraft_fem::magnetostatic::PointB;
use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::{harmonic, heat, magnetostatic};
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_model::ElementKind;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::harmonic::{HarmonicFrame, HarmonicResult};
use fieldcraft_solver::heat::{ElementFlux, HeatResult, LoadFlow};
use fieldcraft_solver::magnetostatic::{BodyForce, ElementB, MagnetostaticResult};
use serde_json::{Value, json};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-harmonic-heat";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// One harmonic frame over `nodes` nodes and `points` reference points, with a rotation when `rotation` is set.
fn harmonic_frame(frequency: f64, nodes: usize, seed: f64, rotation: bool, points: usize) -> HarmonicFrame {
    let field = |k: f64| (0..nodes).map(|i| [seed + i as f64, -(i as f64) * k, 1e-9 * seed]).collect::<Vec<[f64; 3]>>();
    HarmonicFrame {
        frequency,
        displacement: field(0.5),
        displacement_imag: field(-0.25),
        rotation: if rotation { field(0.1) } else { Vec::new() },
        rotation_imag: if rotation { field(0.2) } else { Vec::new() },
        point_motion: (0..points).map(|i| [seed, i as f64, 0.25, -1.0, 0.0, 1e3 * seed]).collect(),
        point_motion_imag: (0..points).map(|i| [0.5, -(i as f64), seed, 0.0, 2.0, -1e-3]).collect(),
    }
}

/// Three frames over three nodes: rotation in the first and third, two reference points.
fn harmonic() -> HarmonicResult {
    HarmonicResult {
        step: "Harmonic".into(),
        nodes: vec![1, 2, 5],
        reference_points: vec![("tip".into(), 5), ("base".into(), 1)],
        frames: vec![harmonic_frame(10.0, 3, 1.0, true, 2), harmonic_frame(20.5, 3, 2.0, false, 2), harmonic_frame(40.0, 3, 3.0, true, 2)],
        stats: Stats { dofs: 9, equations: 8, factor_entries: 20, lanczos_vectors: 0 },
        warnings: vec!["first".into(), "second ünïcode".into()],
    }
}

/// Frames without any rotation: the rotation fields are not declared.
fn harmonic_without_rotation() -> HarmonicResult {
    HarmonicResult {
        step: "Harmonic".into(),
        nodes: vec![1, 2, 5],
        reference_points: Vec::new(),
        frames: vec![harmonic_frame(5.0, 3, 1.0, false, 0), harmonic_frame(6.0, 3, 2.0, false, 0)],
        stats: Stats::default(),
        warnings: Vec::new(),
    }
}

/// A harmonic result with no frame: no frame set, no table rows.
fn harmonic_no_frames() -> HarmonicResult {
    HarmonicResult {
        step: "Harmonic".into(),
        nodes: vec![4, 9],
        reference_points: Vec::new(),
        frames: Vec::new(),
        stats: Stats::default(),
        warnings: vec!["w".into()],
    }
}

/// Four times over four nodes, with flux, reaction, two elements and two loads.
fn heat() -> HeatResult {
    HeatResult {
        step: "Heat".into(),
        nodes: vec![1, 2, 3, 4],
        end_time: 2.0,
        times: vec![0.0, 0.5, 1.0, 2.0],
        frames: (0..4).map(|k| (0..4).map(|i| 293.15 + 10.0 * k as f64 + i as f64).collect()).collect(),
        flux: (0..4).map(|i| [i as f64, -0.5, 1e-6]).collect(),
        elements: vec![
            ElementFlux {
                label: 7,
                kind: ElementKind::Tet4,
                points: vec![PointFlux { xyz: [0.0, 0.0, 0.0], flux: [1.0, 0.0, 0.0] }, PointFlux { xyz: [1.0, 0.0, 0.0], flux: [0.5, 0.5, 0.0] }],
            },
            ElementFlux { label: 9, kind: ElementKind::Hex8, points: vec![PointFlux { xyz: [0.5, 0.5, 0.5], flux: [0.0, 0.0, -2.0] }] },
        ],
        reaction: vec![1.0, 0.0, -1.0, 0.25],
        loads: vec![
            LoadFlow { name: "inflow".into(), kind: "heat_flux".into(), heat: 12.5 },
            LoadFlow { name: "sink".into(), kind: "convection".into(), heat: -3.0 },
        ],
        applied_total: 12.5,
        reaction_total: 9.5,
        stats: Stats { dofs: 4, equations: 4, factor_entries: 10, lanczos_vectors: 0 },
        warnings: vec!["heat warning".into()],
        table_ranges: Vec::new(),
        history: None,
    }
}

/// A transient heat result with no flux and no reaction: both fields are absent.
fn heat_transient() -> HeatResult {
    HeatResult {
        step: "Transient".into(),
        nodes: vec![1, 2],
        end_time: 1.0,
        times: vec![0.0, 1.0],
        frames: vec![vec![300.0, 301.5], vec![305.0, 306.0]],
        flux: Vec::new(),
        elements: Vec::new(),
        reaction: Vec::new(),
        loads: Vec::new(),
        applied_total: 0.0,
        reaction_total: 0.0,
        stats: Stats::default(),
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        history: None,
    }
}

/// Two elements over three nodes, with two bodies, a potential and a field.
fn magnetostatic() -> MagnetostaticResult {
    MagnetostaticResult {
        step: "Magnetostatic".into(),
        nodes: vec![1, 2, 3],
        potential: vec![0.1, -0.2, 0.3],
        b: vec![[0.0, 0.0, 1.0], [1e-3, 0.0, -1.0], [0.5, 0.5, 0.0]],
        elements: vec![
            ElementB {
                label: 3,
                kind: ElementKind::Tri3,
                points: vec![PointB { xyz: [0.0, 0.0, 0.0], b: [0.0, 0.0, 1.0] }, PointB { xyz: [1.0, 0.0, 0.0], b: [1e-3, 0.0, 0.0] }],
            },
            ElementB { label: 4, kind: ElementKind::Quad4, points: vec![PointB { xyz: [0.0, 1.0, 0.0], b: [0.5, 0.5, 0.0] }] },
        ],
        bodies: vec![
            BodyForce { name: "rotor".into(), force: [1.0, -2.0], torque: 0.5 },
            BodyForce { name: "stator".into(), force: [0.0, 0.0], torque: 0.0 },
        ],
        stats: Stats { dofs: 3, equations: 3, factor_entries: 3, lanczos_vectors: 0 },
        warnings: vec!["magnetic".into()],
    }
}

fn commit(store: &mut MemoryStore, w: &mut StepWriter, head: &Value, frames: &[(String, u64)]) -> Result<(), Error> {
    let counts: Vec<(&str, u64)> = frames.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(store, head, &counts)
}

fn stored_harmonic(r: &HarmonicResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = harmonic::write(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn stored_heat(r: &HeatResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = heat::write(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn stored_magnetostatic(r: &MagnetostaticResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = magnetostatic::write(&mut store, &mut w, r, enc)?;
    commit(&mut store, &mut w, &head, &frames)?;
    Ok(store)
}

fn read_harmonic(store: &MemoryStore) -> Result<HarmonicResult, Error> {
    harmonic::read(&StepReader::open(store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

fn read_heat(store: &MemoryStore) -> Result<HeatResult, Error> {
    heat::read(&StepReader::open(store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

fn read_magnetostatic(store: &MemoryStore) -> Result<MagnetostaticResult, Error> {
    magnetostatic::read(&StepReader::open(store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

fn round_trip_harmonic(r: &HarmonicResult) -> Result<HarmonicResult, Error> {
    read_harmonic(&stored_harmonic(r, Encoding::LOSSLESS)?)
}

fn round_trip_heat(r: &HeatResult) -> Result<HeatResult, Error> {
    read_heat(&stored_heat(r, Encoding::LOSSLESS)?)
}

fn round_trip_magnetostatic(r: &MagnetostaticResult) -> Result<MagnetostaticResult, Error> {
    read_magnetostatic(&stored_magnetostatic(r, Encoding::LOSSLESS)?)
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

/// Three frames, rotation in two, two reference points: reads back equal.
#[test]
fn harmonic_round_trip() -> Result<(), Error> {
    let r = harmonic();
    assert_eq!(round_trip_harmonic(&r)?, r);
    Ok(())
}

/// Frames with no rotation declare no rotation field and read back equal.
#[test]
fn harmonic_without_rotation_round_trip() -> Result<(), Error> {
    let r = harmonic_without_rotation();
    assert_eq!(round_trip_harmonic(&r)?, r);
    Ok(())
}

/// A harmonic result with no frame writes no frame set and reads back equal.
#[test]
fn harmonic_without_frames_round_trip() -> Result<(), Error> {
    let r = harmonic_no_frames();
    assert_eq!(round_trip_harmonic(&r)?, r);
    Ok(())
}

/// Four times, flux and reaction present, two elements and two loads: reads back equal.
#[test]
fn heat_round_trip() -> Result<(), Error> {
    let r = heat();
    assert_eq!(round_trip_heat(&r)?, r);
    Ok(())
}

/// A transient heat result with flux and reaction empty reads back equal.
#[test]
fn heat_transient_without_flux_round_trip() -> Result<(), Error> {
    let r = heat_transient();
    assert_eq!(round_trip_heat(&r)?, r);
    Ok(())
}

/// Two elements and two bodies: reads back equal.
#[test]
fn magnetostatic_round_trip() -> Result<(), Error> {
    let mut r = magnetostatic();
    assert_eq!(magnetostatic::schema(&r), 1);
    assert_eq!(round_trip_magnetostatic(&r)?, r);
    r.potential.clear();
    assert_eq!(magnetostatic::schema(&r), 2);
    assert_eq!(round_trip_magnetostatic(&r)?, r);
    r.elements.clear();
    assert!(magnetostatic::check(&r).is_err());
    r.b.clear();
    assert_eq!(round_trip_magnetostatic(&r)?, r);
    Ok(())
}

/// A frame frequency that is zero or not finite is refused at write.
#[test]
fn harmonic_non_positive_frequency_is_refused_at_write() -> Result<(), Error> {
    for frequency in [0.0, f64::NAN] {
        let mut r = harmonic();
        r.frames[1].frequency = frequency;
        let mut store = MemoryStore::new(BUDGET);
        let mut w = StepWriter::create(&mut store, key(STEP)?)?;
        let result = harmonic::write(&mut store, &mut w, &r, Encoding::LOSSLESS);
        assert!(invalid(&result), "frequency {frequency}: {result:?}");
    }
    Ok(())
}

/// A stored frequency of zero is refused at read.
#[test]
fn harmonic_zero_frequency_is_refused_at_read() -> Result<(), Error> {
    let mut store = stored_harmonic(&harmonic(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "frames/frequency", |data, _| data.iter_mut().for_each(|b| *b = 0))?;
    let result = read_harmonic(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A displacement truncated by one frame is refused with `Invalid`.
#[test]
fn harmonic_truncated_displacement_is_refused() -> Result<(), Error> {
    let mut store = stored_harmonic(&harmonic(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "frames/displacement", drop_last_row)?;
    let result = read_harmonic(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// The frame table's rotation flags, truncated by one row, are refused with `Invalid`.
#[test]
fn harmonic_truncated_rotation_flags_are_refused() -> Result<(), Error> {
    let mut store = stored_harmonic(&harmonic(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/frames/rotation_present", drop_last_row)?;
    let result = read_harmonic(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A temperature frame truncated by one frame is refused with `Invalid`.
#[test]
fn heat_truncated_temperature_is_refused() -> Result<(), Error> {
    let mut store = stored_heat(&heat(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "frames/temperature", drop_last_row)?;
    let result = read_heat(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// An element kind name that is not an element kind is refused at read, for heat and magnetostatic results.
#[test]
fn unknown_element_kind_is_refused() -> Result<(), Error> {
    let mut store = stored_heat(&heat(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/elements/kind_values", |data, _| data.iter_mut().for_each(|b| *b = b'x'))?;
    let result = read_heat(&store);
    assert!(invalid(&result), "heat: {result:?}");

    let mut store = stored_magnetostatic(&magnetostatic(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/elements/kind_values", |data, _| data.iter_mut().for_each(|b| *b = b'x'))?;
    let result = read_magnetostatic(&store);
    assert!(invalid(&result), "magnetostatic: {result:?}");
    Ok(())
}

/// A magnetic potential truncated by one node is refused with `Invalid`.
#[test]
fn magnetostatic_truncated_potential_is_refused() -> Result<(), Error> {
    let mut store = stored_magnetostatic(&magnetostatic(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "potential", drop_last_row)?;
    let result = read_magnetostatic(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// Declared omissions cannot disguise a missing or unexpected array.
#[test]
fn partial_results_must_match_their_declarations() -> Result<(), Error> {
    let mut h = heat();
    h.frames.clear();
    h.times = vec![h.end_time];
    assert_eq!(heat::schema(&h), 2);
    assert_eq!(round_trip_heat(&h)?, h);
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = heat::write(&mut store, &mut w, &h, Encoding::LOSSLESS)?;
    head["fields"]["temperature"] = json!(true);
    commit(&mut store, &mut w, &head, &frames)?;
    assert!(invalid(&read_heat(&store)));

    let mut m = magnetostatic();
    m.potential.clear();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = magnetostatic::write(&mut store, &mut w, &m, Encoding::LOSSLESS)?;
    head["fields"]["potential"] = json!(true);
    commit(&mut store, &mut w, &head, &frames)?;
    assert!(invalid(&read_magnetostatic(&store)));
    Ok(())
}

/// A head member of the wrong type is refused.
#[test]
fn head_of_wrong_type_is_refused() -> Result<(), Error> {
    let r = heat();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = heat::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    if let Some(object) = head.as_object_mut() {
        object.insert("stats".into(), json!("heavy"));
    }
    commit(&mut store, &mut w, &head, &frames)?;
    let result = read_heat(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// Non-finite heat totals and load heats, and magnetostatic body forces, read back bit for bit.
#[test]
fn non_finite_totals_loads_and_bodies_read_back_bit_for_bit() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let [payload, signalling, up, down] = common::ODD;
    let mut h = heat();
    (h.applied_total, h.reaction_total) = (payload, up);
    for load in &mut h.loads {
        load.heat = signalling;
    }
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Heat(h)));
    let mut m = magnetostatic();
    for body in &mut m.bodies {
        (body.force, body.torque) = ([down, payload], up);
    }
    m.potential.iter_mut().for_each(|v| *v = signalling);
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Magnetostatic(m)));
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let all = [
        StepResult::Harmonic(harmonic()),
        StepResult::Harmonic(harmonic_without_rotation()),
        StepResult::Harmonic(harmonic_no_frames()),
        StepResult::Heat(heat()),
        StepResult::Heat(heat_transient()),
        StepResult::Magnetostatic(magnetostatic()),
    ];
    for r in &all {
        common::assert_bit_exact(SolvedRef::Implicit(r));
    }
}
#[test]
fn pilot_domains_reject_ambiguous_or_incomplete_tables() {
    let mut h = heat();
    h.frames.clear();
    h.times = vec![h.end_time];
    h.elements.clear();
    assert!(heat::check(&h).is_err());
    let mut h = heat();
    h.elements[0].points.clear();
    assert!(heat::check(&h).is_err());
    let mut h = heat();
    h.loads[1].name = h.loads[0].name.clone();
    assert!(heat::check(&h).is_err());
    let mut m = magnetostatic();
    m.elements[1].label = m.elements[0].label;
    assert!(magnetostatic::check(&m).is_err());
    let mut m = magnetostatic();
    m.bodies[1].name = m.bodies[0].name.clone();
    assert!(magnetostatic::check(&m).is_err());
}
