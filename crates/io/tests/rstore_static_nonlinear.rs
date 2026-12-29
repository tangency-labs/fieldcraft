//! The `static` kind's nonlinear history on the results store: the history, its frame set, the end state and the
//! contacts read back equal to what was written, and every hostile edit is refused.

mod common;

use std::collections::BTreeMap;

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::static_;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_model::ElementKind;
use fieldcraft_solver::analysis::{ElementStress, PointResult, StaticResult, Stats};
use fieldcraft_solver::contact::{CohesiveResult, Committed, ContactResult, Status};
use fieldcraft_solver::nonlinear::{CriticalKind, CriticalPoint, EndState, Frame, History, Increment, Iteration, PointFrame};
use serde_json::json;

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-static-nonlinear";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// Three nodes, nine dofs, two elements without points, and no reaction, rotation or stress.
fn base() -> StaticResult {
    let element = |label: u32| ElementStress { label, kind: ElementKind::Hex8, points: Vec::new(), nodal: Vec::new(), plastic_strain: Vec::new() };
    StaticResult {
        step: "Static".into(),
        nodes: vec![1, 2, 5],
        displacement: vec![[0.1, -0.2, 0.3], [1.5, 0.0, -2.25], [1e-9, 3.0, -0.0]],
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: Vec::new(),
        von_mises: Vec::new(),
        elements: vec![element(10), element(11)],
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [0.0, 0.0, -10.0],
        reaction_total: [0.0, 0.0, 10.0],
        stats: Stats { dofs: 9, equations: 8, factor_entries: 20, lanczos_vectors: 0 },
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    }
}

/// Writes `r` as one committed step with the frame counts `write` returns.
fn stored(r: &StaticResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = static_::write(&mut store, &mut w, r, enc)?;
    let counts: Vec<(&str, u64)> = frames.iter().map(|(s, n)| (s.as_str(), *n)).collect();
    w.commit(&mut store, &head, &counts)?;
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

fn invalid<T: std::fmt::Debug>(result: &Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

fn flat3(values: &[[f64; 3]]) -> Vec<f64> {
    values.iter().flatten().copied().collect()
}

/// The three contacts' end-of-step set: a slide with shear and slip, a tie with no shear or slip and a gap of None.
fn contacts() -> Vec<ContactResult> {
    let slide = ContactResult {
        name: "slide".into(),
        nodes: vec![1, 5],
        pressure: vec![10.0, 0.0],
        multiplier: vec![-10.0, 0.0],
        shear: vec![[0.5, 0.0, 0.25], [0.0, 1.0, -1.0]],
        slip: vec![[0.0; 3], [0.1, 0.2, 0.3]],
        gap: vec![Some(0.0), Some(-1e-6)],
        status: vec![Status::Closed, Status::Stick],
        force: [0.0, 0.0, 10.0],
        normal_force: 10.0,
        penetration: 1e-6,
        augmentations: 2,
        cohesive: None,
    };
    let tie = ContactResult {
        name: "tie".into(),
        nodes: vec![1, 2, 5],
        pressure: vec![0.5, 0.25, 0.0],
        multiplier: vec![0.5, 0.25, 0.0],
        shear: Vec::new(),
        slip: Vec::new(),
        gap: vec![None, Some(0.5), None],
        status: vec![Status::Open, Status::Slip, Status::Closed],
        force: [0.0; 3],
        normal_force: 0.75,
        penetration: -0.0,
        augmentations: 0,
        cohesive: Some(CohesiveResult {
            opening: vec![0.1, -0.2, 0.0],
            traction: vec![5.0, 0.0, 0.0],
            damage: vec![0.5, 1.0, 0.0],
            area: vec![1.0, 2.0, 0.0],
            failed_area: 2.0,
            dissipated: 0.75,
        }),
    };
    vec![slide, tie]
}

/// The end-state contact history of `contacts()`, in the same order.
fn committed() -> Vec<Committed> {
    vec![
        Committed { multipliers: vec![-10.0, 0.0], traction: vec![[0.0, 0.0, 10.0], [0.0; 3]], slipping: vec![false, true], opening: Vec::new() },
        Committed { multipliers: vec![0.5, 0.25, 0.0], traction: Vec::new(), slipping: Vec::new(), opening: vec![0.1, 0.2, 0.0] },
    ]
}

fn iteration(seed: f64) -> Iteration {
    Iteration { force: seed, displacement: seed * 0.5, energy: seed * seed, line_search: 1.0, negative_pivots: 0, augmentation: 0 }
}

/// Three frames over the three nodes and the two reference points: the first two carry stress, the third carries
/// reactions at nodes 0 and 2; the second carries the contacts.
fn frames() -> Vec<Frame> {
    let disp = |seed: f64| vec![[seed, 0.0, -seed], [seed * 2.0, 1.0, 0.0], [0.0, seed, 1e-300]];
    let points =
        |seed: f64| vec![PointFrame { displacement: [seed; 6], reaction: [-seed; 6] }, PointFrame { displacement: [0.0; 6], reaction: [0.0; 6] }];
    let stress = |seed: f64| vec![[seed; 6], [seed * 0.5, 0.0, 1.0, 2.0, 3.0, -seed], [-seed; 6]];
    vec![
        Frame {
            load_factor: 0.25,
            displacement: disp(0.1),
            reaction: Vec::new(),
            reference_points: points(0.1),
            stress: stress(1.0),
            contacts: Vec::new(),
            plastic_strain: Vec::new(),
            element_plastic_strain: Vec::new(),
        },
        Frame {
            load_factor: 0.5,
            displacement: disp(0.2),
            reaction: Vec::new(),
            reference_points: points(0.2),
            stress: stress(2.0),
            contacts: contacts(),
            plastic_strain: Vec::new(),
            element_plastic_strain: Vec::new(),
        },
        Frame {
            load_factor: 0.75,
            displacement: disp(0.3),
            reaction: vec![(0, [1.0, 0.0, 0.0]), (2, [0.0, -2.0, 0.5])],
            reference_points: vec![
                PointFrame { displacement: [0.0, 0.0, -1.0, 0.0, 0.0, 0.25], reaction: [1.0, -1.0, 2.0, 0.0, 0.0, 3.0] },
                PointFrame { displacement: [0.0; 6], reaction: [0.0; 6] },
            ],
            stress: Vec::new(),
            contacts: Vec::new(),
            plastic_strain: Vec::new(),
            element_plastic_strain: Vec::new(),
        },
    ]
}

/// Three increments (the second with a cutback and no iterations, the third with three), one critical point, and the
/// end state with temperatures and follower magnitudes.
fn history() -> History {
    let stalled = Iteration { force: 3.0, displacement: 0.1, energy: 1e-12, line_search: 0.5, negative_pivots: 2, augmentation: 1 };
    let increments = vec![
        Increment {
            number: 1,
            load_factor: 0.25,
            size: 0.25,
            iterations: vec![iteration(1.0), iteration(0.5)],
            converged: true,
            cutback: None,
            negative_pivots: 0,
            augmentations: 0,
        },
        Increment {
            number: 2,
            load_factor: 0.5,
            size: 0.125,
            iterations: Vec::new(),
            converged: true,
            cutback: Some("halved after a stall".into()),
            negative_pivots: 0,
            augmentations: 0,
        },
        Increment {
            number: 4,
            load_factor: 0.75,
            size: 0.125,
            iterations: vec![iteration(2.0), iteration(1.0), stalled],
            converged: false,
            cutback: None,
            negative_pivots: 1,
            augmentations: 2,
        },
    ];
    let end_state = EndState {
        u: (0..9u32).map(|i| f64::from(i) * 0.1).collect(),
        committed: vec![vec![1.0, 2.0], Vec::new()],
        contact: committed(),
        external: (0..9u32).map(f64::from).collect(),
        dead_external: vec![0.0; 9],
        internal: vec![-0.0; 9],
        follower_mags: BTreeMap::from([("load_a".to_string(), 0.5), ("load_b".to_string(), -1.25)]),
        temperatures: Some((vec![1.0, 0.5, 0.25], vec![20.0, 21.0, 22.0])),
    };
    History {
        increments,
        frames: frames(),
        iterations: 5,
        critical_points: vec![CriticalPoint { kind: CriticalKind::Limit, increment: 4, load_factor: 0.75, negative_before: 0, negative_after: 1 }],
        end_state,
    }
}

/// The base result with two reference points, its history and its end-of-step contacts.
fn nonlinear_result() -> StaticResult {
    let mut r = base();
    r.reference_points = vec![
        PointResult { name: "tip".into(), label: 5, displacement: [0.0, 0.0, -1.0, 0.0, 0.0, 0.25], reaction: [0.0; 6] },
        PointResult { name: "base".into(), label: 1, displacement: [0.0; 6], reaction: [1.0, -1.0, 2.0, 0.0, 0.0, 3.0] },
    ];
    r.contacts = contacts();
    r.nonlinear = Some(history());
    r
}

/// A nonlinear result reads back equal, member by member, bit for bit (Debug prints the sign of zero).
#[test]
fn nonlinear_round_trip() -> Result<(), Error> {
    let r = nonlinear_result();
    let back = round_trip(&r)?;
    assert_eq!(back, r);
    assert_eq!(format!("{back:?}"), format!("{r:?}"));
    Ok(())
}

/// A result without a history writes no history: the head says so and no frame set is committed.
#[test]
fn nonlinear_none_writes_no_history() -> Result<(), Error> {
    let r = base();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = static_::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    assert_eq!(head["nonlinear"], json!(false));
    assert!(frames.is_empty());
    w.commit(&mut store, &head, &[])?;
    assert_eq!(read_back(&store)?, r);
    Ok(())
}

/// The committed count of the frame set is the history's frame count, and each frame reads back.
#[test]
fn frame_count_commit() -> Result<(), Error> {
    let r = nonlinear_result();
    let store = stored(&r, Encoding::LOSSLESS)?;
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(reader.frames("frames"), 3);
    assert_eq!(reader.axis("frames")?, vec![0.25, 0.5, 0.75]);
    let mut buf = Vec::new();
    for (i, frame) in frames().iter().enumerate() {
        reader.frame_f64("frames", "displacement", i as u64, &mut buf)?;
        assert_eq!(buf, flat3(&frame.displacement));
    }
    Ok(())
}

/// Each table array of the nonlinear result, truncated by one row, is refused with `Invalid`.
#[test]
fn truncated_nonlinear_arrays_are_refused() -> Result<(), Error> {
    for path in NONLINEAR_ARRAYS {
        let mut store = stored(&nonlinear_result(), Encoding::LOSSLESS)?;
        rewrite(&mut store, path, |data, row_bytes| {
            let keep = data.len().saturating_sub(row_bytes);
            data.truncate(keep);
        })?;
        let result = read_back(&store);
        assert!(invalid(&result), "{path} truncated by one row: {result:?}");
    }
    Ok(())
}

/// A frame reaction at a node index beyond the node count is refused.
#[test]
fn frame_reaction_index_out_of_range_is_refused() -> Result<(), Error> {
    let mut store = stored(&nonlinear_result(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/frames/reaction_rows_values", |data, _| {
        if let Some(last) = data.last_chunk_mut::<4>() {
            *last = 99u32.to_le_bytes();
        }
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A frame that holds fewer reference points than its result is refused before anything is written.
#[test]
fn frame_reference_points_short_of_the_result_are_refused() -> Result<(), Error> {
    let mut r = nonlinear_result();
    if let Some(f) = r.nonlinear.as_mut().and_then(|h| h.frames.first_mut()) {
        f.reference_points.pop();
    }
    let result = stored(&r, Encoding::LOSSLESS);
    assert!(matches!(&result, Err(Error::Invalid(e)) if e.contains("a frame's reference points has 1 values for 2")), "{:?}", result.err());
    Ok(())
}

/// An end-state displacement vector whose length is not the dof count is refused.
#[test]
fn end_state_length_is_refused() -> Result<(), Error> {
    let mut store = stored(&nonlinear_result(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/end_state/u", |data, row_bytes| {
        let keep = data.len().saturating_sub(row_bytes);
        data.truncate(keep);
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A contact status index beyond the four status names is refused.
#[test]
fn contact_status_index_out_of_range_is_refused() -> Result<(), Error> {
    let mut store = stored(&nonlinear_result(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/contacts/status_values", |data, _| {
        if let Some(last) = data.last_chunk_mut::<4>() {
            *last = 9u32.to_le_bytes();
        }
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// A slip flag other than 0 or 1 is refused.
#[test]
fn slipping_flag_out_of_range_is_refused() -> Result<(), Error> {
    let mut store = stored(&nonlinear_result(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/end_state_contacts/slipping_values", |data, _| {
        if let Some(last) = data.last_chunk_mut::<4>() {
            *last = 2u32.to_le_bytes();
        }
    })?;
    let result = read_back(&store);
    assert!(invalid(&result), "{result:?}");
    Ok(())
}

/// The table arrays of the nonlinear result (end-of-step and frame contacts included), by path under the step.
const NONLINEAR_ARRAYS: &[&str] = &[
    "end_state_temperature_weights",
    "end_state_temperature_offsets",
    "tables/increments/number",
    "tables/increments/load_factor",
    "tables/increments/size",
    "tables/increments/converged",
    "tables/increments/cutback_offsets",
    "tables/increments/cutback_values",
    "tables/increments/cutback_present",
    "tables/increments/negative_pivots",
    "tables/increments/augmentations",
    "tables/increments/iterations_offsets",
    "tables/increments/iterations_values",
    "tables/increments/iteration_negative_pivots_offsets",
    "tables/increments/iteration_negative_pivots_values",
    "tables/increments/iteration_augmentation_offsets",
    "tables/increments/iteration_augmentation_values",
    "tables/critical_points/kind_offsets",
    "tables/critical_points/kind_values",
    "tables/critical_points/increment",
    "tables/critical_points/negative_before",
    "tables/critical_points/negative_after",
    "tables/critical_points/load_factor",
    "tables/frames/stress_present",
    "tables/frames/reaction_rows_offsets",
    "tables/frames/reaction_rows_values",
    "tables/frames/reaction_offsets",
    "tables/frames/reaction_values",
    "tables/frames/reference_points_offsets",
    "tables/frames/reference_points_values",
    "tables/end_state/u",
    "tables/end_state/external",
    "tables/end_state/dead_external",
    "tables/end_state/internal",
    "tables/end_state_elements/committed_offsets",
    "tables/end_state_elements/committed_values",
    "tables/end_state_contacts/multipliers_offsets",
    "tables/end_state_contacts/multipliers_values",
    "tables/end_state_contacts/traction_offsets",
    "tables/end_state_contacts/traction_values",
    "tables/end_state_contacts/slipping_offsets",
    "tables/end_state_contacts/slipping_values",
    "tables/end_state_contacts/opening_offsets",
    "tables/end_state_contacts/opening_values",
    "tables/contacts/name_offsets",
    "tables/contacts/name_values",
    "tables/contacts/force",
    "tables/contacts/normal_force",
    "tables/contacts/penetration",
    "tables/contacts/augmentations",
    "tables/contacts/nodes_offsets",
    "tables/contacts/nodes_values",
    "tables/contacts/pressure_offsets",
    "tables/contacts/pressure_values",
    "tables/contacts/multiplier_offsets",
    "tables/contacts/multiplier_values",
    "tables/contacts/shear_offsets",
    "tables/contacts/shear_values",
    "tables/contacts/slip_offsets",
    "tables/contacts/slip_values",
    "tables/contacts/gap_offsets",
    "tables/contacts/gap_values",
    "tables/contacts/gap_present_offsets",
    "tables/contacts/gap_present_values",
    "tables/contacts/status_offsets",
    "tables/contacts/status_values",
    "tables/contacts/bond_opening_offsets",
    "tables/contacts/bond_opening_values",
    "tables/contacts/bond_traction_offsets",
    "tables/contacts/bond_traction_values",
    "tables/contacts/bond_damage_offsets",
    "tables/contacts/bond_damage_values",
    "tables/contacts/bond_area_offsets",
    "tables/contacts/bond_area_values",
    "tables/contacts/bond_failed_area",
    "tables/contacts/bond_dissipated",
    "tables/frame_contacts/frame",
    "tables/frame_contacts/name_offsets",
    "tables/frame_contacts/name_values",
    "tables/frame_contacts/force",
    "tables/frame_contacts/normal_force",
    "tables/frame_contacts/penetration",
    "tables/frame_contacts/augmentations",
    "tables/frame_contacts/nodes_offsets",
    "tables/frame_contacts/nodes_values",
    "tables/frame_contacts/pressure_offsets",
    "tables/frame_contacts/pressure_values",
    "tables/frame_contacts/multiplier_offsets",
    "tables/frame_contacts/multiplier_values",
    "tables/frame_contacts/shear_offsets",
    "tables/frame_contacts/shear_values",
    "tables/frame_contacts/slip_offsets",
    "tables/frame_contacts/slip_values",
    "tables/frame_contacts/gap_offsets",
    "tables/frame_contacts/gap_values",
    "tables/frame_contacts/gap_present_offsets",
    "tables/frame_contacts/gap_present_values",
    "tables/frame_contacts/status_offsets",
    "tables/frame_contacts/status_values",
    "tables/frame_contacts/bond_opening_offsets",
    "tables/frame_contacts/bond_opening_values",
    "tables/frame_contacts/bond_traction_offsets",
    "tables/frame_contacts/bond_traction_values",
    "tables/frame_contacts/bond_damage_offsets",
    "tables/frame_contacts/bond_damage_values",
    "tables/frame_contacts/bond_area_offsets",
    "tables/frame_contacts/bond_area_values",
    "tables/frame_contacts/bond_failed_area",
    "tables/frame_contacts/bond_dissipated",
];

/// Non-finite totals and follower magnitudes read back bit for bit.
#[test]
fn non_finite_totals_and_follower_magnitudes_read_back_bit_for_bit() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    let [payload, signalling, up, down] = common::ODD;
    let mut r = nonlinear_result();
    r.applied_total = [payload, up, down];
    if let Some(h) = r.nonlinear.as_mut() {
        h.end_state.follower_mags = BTreeMap::from([("load_a".to_string(), signalling), ("load_b".to_string(), down)]);
    }
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Static(r)));
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    use fieldcraft_solver::StepResult;
    for r in [base(), nonlinear_result()] {
        common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Static(r)));
    }
}

/// #1305: the equivalent plastic strain reads back at the end of the step and in the frames that kept it, at the
/// nodes and at the elements' integration points; a frame that kept none stays without.
#[test]
fn plastic_strain_round_trip() -> Result<(), Error> {
    let mut r = nonlinear_result();
    r.elements[0].plastic_strain = vec![0.0, 1e-3, 2.5e-3];
    r.plastic_strain = vec![1e-3, 0.0, 2e-3];
    if let Some(h) = r.nonlinear.as_mut() {
        for (k, f) in h.frames.iter_mut().enumerate() {
            if k != 1 {
                let seed = 1e-4 * (k as f64 + 1.0);
                f.plastic_strain = vec![seed, 0.0, 2.0 * seed];
                f.element_plastic_strain = vec![vec![0.0, seed, 3.0 * seed], Vec::new()];
            }
        }
    }
    let back = round_trip(&r)?;
    assert_eq!(back, r);
    let frames = &back.nonlinear.as_ref().map(|h| h.frames.clone()).unwrap_or_default();
    assert!(frames.first().is_some_and(Frame::has_plastic_strain) && frames.get(1).is_some_and(|f| !f.has_plastic_strain()));

    // A frame whose points do not match the result's elements is refused before it is written.
    let mut bad = r.clone();
    if let Some(f) = bad.nonlinear.as_mut().and_then(|h| h.frames.first_mut()) {
        f.element_plastic_strain[0].pop();
    }
    assert!(matches!(round_trip(&bad), Err(Error::Invalid(_))));
    Ok(())
}
