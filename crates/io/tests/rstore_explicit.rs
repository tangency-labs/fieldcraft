//! The `explicit` kind on the results store: an explicit run's frames, history, controlling elements, erosions, contact
//! summaries, mass scaling and summary read back equal to what was written, and every hostile edit is refused.

mod common;

use fieldcraft_explicit::contact::Adjustment;
use fieldcraft_explicit::{
    BeamForces, BeamFrame, ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Failure, Frame, History, MassScalingSummary,
    ReferencePointFrame, ReferencePointResult, ShellFrame, ShellStress,
};
use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::explicit;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-explicit";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

fn energies(k: f64) -> Energies {
    Energies {
        kinetic: k,
        internal: 2.0 * k,
        hourglass: 0.5 * k,
        viscous: 0.25 * k,
        external: 3.0 * k,
        constraint: 0.0,
        contact: 0.125 * k,
        added_kinetic: 0.0625 * k,
        friction: 0.03125 * k,
        plastic: 0.5 * k + 1.0,
        eroded: 0.1 * k,
        balance: -1e-9 * k,
    }
}

/// A frame: three nodes of displacement and velocity scaled by `s`, two element rows of plastic strain and damage.
fn frame(time: f64, s: f64, stress: bool, failed: [bool; 2]) -> Frame {
    Frame {
        time,
        displacement: vec![[0.0; 3], [0.1 * s, -0.2 * s, 0.3], [0.0, 0.0, -s]],
        velocity: vec![[1.0 * s, 0.0, 0.0], [0.0, 0.5 * s, -1.0], [s, s, s]],
        stress: if stress { vec![[1e6 * s, 0.0, 0.0, 0.0, 0.0, 0.0], [2e6, 0.0, 0.0, 0.0, 0.0, -s]] } else { Vec::new() },
        strain: Vec::new(),
        plastic_strain: vec![0.1 * s, 0.0],
        damage: vec![0.0, 0.5 * s],
        temperature: Vec::new(),
        failed: failed.to_vec(),
        rotation: Vec::new(),
        angular_velocity: Vec::new(),
        beams: Vec::new(),
        shells: Vec::new(),
        reference_points: Vec::new(),
    }
}

/// Three nodes, two elements; three frames (stress in two of them, a failed element in all), five history samples
/// with two history nodes and one contact, two erosions, two contact summaries and a mass scaling.
fn base() -> ExplicitResult {
    let samples = 5;
    let sample = |i: usize| i as f64;
    ExplicitResult {
        step: "Explicit".into(),
        nodes: vec![1, 4, 9],
        elements: vec![2, 3],
        frames: vec![frame(0.0, 1.0, true, [false, false]), frame(0.5, 2.0, false, [false, true]), frame(1.0, 3.0, true, [false, true])],
        history: History {
            time: (0..samples).map(|i| 0.1 * sample(i)).collect(),
            increment: vec![1e-3, 1e-3, 9e-4, 9e-4, 8e-4],
            energies: (0..samples).map(|i| energies(1.0 + sample(i))).collect(),
            momentum: (0..samples).map(|i| [sample(i), -0.5 * sample(i), 0.25 * sample(i)]).collect(),
            constraint_force: (0..samples).map(|i| [0.0, 0.0, 0.125 * sample(i)]).collect(),
            contact_force: (0..samples).map(|i| vec![0.5 * sample(i)]).collect(),
            nodes: vec![1, 9],
            displacement: (0..samples).map(|i| vec![[sample(i), 0.0, 0.0], [0.0, 0.0, sample(i)]]).collect(),
            velocity: (0..samples).map(|i| vec![[0.0, sample(i), 0.0], [0.0, 0.0, -sample(i)]]).collect(),
            constraint_moment: Vec::new(),
            rotation: Vec::new(),
            angular_velocity: Vec::new(),
            reference_points: Vec::new(),
        },
        controlling: vec![ControllingElement { label: 2, increment: 1e-3 }, ControllingElement { label: 3, increment: 8e-4 }],
        initial_increment: 1e-6,
        increments: 5,
        time: 0.4,
        completed: true,
        total_mass: 2.5,
        energy: energies(2.0),
        initial_kinetic: 0.5,
        eroded: vec![
            ErodedElement { label: 2, time: 0.1, failure: Failure::Damage, internal_energy: 0.5 },
            ErodedElement { label: 3, time: 0.3, failure: Failure::PlasticStrain, internal_energy: 0.25 },
        ],
        contacts: vec![
            ContactSummary {
                name: "contact_a".into(),
                adjusted: vec![Adjustment { node: 1, element: 2, face: 3, depth: 0.01 }],
                peak_force: 5.0,
                peak_time: 0.2,
                first_contact: Some(0.05),
                last_contact: None,
                max_penetration: 1e-3,
                friction: 0.3,
            },
            ContactSummary { name: "self".into(), ..ContactSummary::default() },
        ],
        mass_scaling: Some(MassScalingSummary {
            target_increment: 1e-5,
            elements: 2,
            added_mass: 0.01,
            fraction: 0.001,
            sections: vec![("steel".into(), 0.02), ("rubber".into(), 0.0)],
        }),
        reference_points: Vec::new(),
        warnings: vec!["a warning".into()],
    }
}

/// A run with no frames, no history, no erosions, contacts or mass scaling: every optional part empty.
fn empty() -> ExplicitResult {
    ExplicitResult {
        step: "Empty".into(),
        nodes: vec![1],
        elements: Vec::new(),
        frames: Vec::new(),
        history: History::default(),
        controlling: Vec::new(),
        initial_increment: 0.0,
        increments: 0,
        time: 0.0,
        completed: false,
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

/// Writes `r` as one committed step, committing its frame set at the count the writer reports.
fn stored(r: &ExplicitResult, enc: Encoding) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, frames) = explicit::write(&mut store, &mut w, r, enc)?;
    let committed: Vec<(&str, u64)> = frames.iter().map(|(set, count)| (set.as_str(), *count)).collect();
    w.commit(&mut store, &head, &committed)?;
    Ok(store)
}

fn read_back(store: &MemoryStore) -> Result<ExplicitResult, Error> {
    let budget = ReadBudget::new(BUDGET);
    let reader = StepReader::open(store, key(STEP)?, &budget)?;
    explicit::read(&reader)
}

fn round_trip(r: &ExplicitResult) -> Result<ExplicitResult, Error> {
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

fn invalid<T>(result: &Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

fn energy_bits(e: &Energies) -> [u64; 12] {
    [
        e.kinetic.to_bits(),
        e.internal.to_bits(),
        e.hourglass.to_bits(),
        e.viscous.to_bits(),
        e.external.to_bits(),
        e.constraint.to_bits(),
        e.contact.to_bits(),
        e.added_kinetic.to_bits(),
        e.friction.to_bits(),
        e.plastic.to_bits(),
        e.eroded.to_bits(),
        e.balance.to_bits(),
    ]
}

#[test]
fn run_with_frames_history_and_tables_round_trips() -> Result<(), Error> {
    let r = base();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

#[test]
fn run_with_every_optional_part_empty_round_trips() -> Result<(), Error> {
    let r = empty();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

#[test]
fn summary_nan_round_trips_bit_for_bit() -> Result<(), Error> {
    let mut r = base();
    r.energy.internal = f64::NAN;
    r.initial_kinetic = f64::NAN;
    r.total_mass = f64::NEG_INFINITY;
    let back = round_trip(&r)?;
    assert_eq!(energy_bits(&back.energy), energy_bits(&r.energy));
    assert_eq!(back.initial_kinetic.to_bits(), r.initial_kinetic.to_bits());
    assert_eq!(back.total_mass, r.total_mass);
    assert_eq!(back.frames, r.frames);
    assert_eq!(back.history, r.history);
    assert_eq!(back.contacts, r.contacts);
    Ok(())
}

/// Non-finite mass scaling floats, section masses and adjustment depths read back bit for bit.
#[test]
fn non_finite_mass_scaling_and_adjustments_read_back_bit_for_bit() {
    let [payload, signalling, up, down] = common::ODD;
    let mut r = base();
    if let Some(m) = r.mass_scaling.as_mut() {
        (m.target_increment, m.added_mass, m.fraction) = (payload, signalling, up);
        m.sections = vec![("Steel".into(), down), ("Foam".into(), payload)];
    }
    for c in &mut r.contacts {
        for a in &mut c.adjusted {
            a.depth = signalling;
        }
    }
    common::assert_bit_exact(fieldcraft_io::results::SolvedRef::Explicit(&r));
}

#[test]
fn labels_not_ascending_are_refused() -> Result<(), Error> {
    let mut store = stored(&base(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "nodes", |bytes, _| {
        if bytes.len() >= 8 {
            for i in 0..4 {
                bytes.swap(i, 4 + i);
            }
        }
    })?;
    assert!(invalid(&read_back(&store)));
    Ok(())
}

#[test]
fn truncated_arrays_are_refused() -> Result<(), Error> {
    let paths = [
        "tables/eroded/label",
        "tables/eroded/time",
        "tables/controlling/increment",
        "tables/history/time",
        "tables/history/energies",
        "tables/summary/energy",
        "tables/contacts/peak_force",
        "tables/contacts/first_contact_present",
        "tables/frames/stress_present",
        "tables/frames/failed_present",
    ];
    for path in paths {
        let mut store = stored(&base(), Encoding::LOSSLESS)?;
        rewrite(&mut store, path, |data, row_bytes| data.truncate(data.len().saturating_sub(row_bytes)))?;
        assert!(invalid(&read_back(&store)), "{path} truncated by one row was read");
    }
    Ok(())
}

#[test]
fn truncated_frame_field_is_refused() -> Result<(), Error> {
    let mut store = stored(&base(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "frames/stress", |data, row_bytes| data.truncate(data.len().saturating_sub(row_bytes)))?;
    assert!(invalid(&read_back(&store)));
    Ok(())
}

#[test]
fn unknown_failure_name_is_refused() -> Result<(), Error> {
    let mut store = stored(&base(), Encoding::LOSSLESS)?;
    rewrite(&mut store, "tables/eroded/failure_values", |bytes, _| {
        if let Some(first) = bytes.first_mut() {
            *first = b'x';
        }
    })?;
    assert!(invalid(&read_back(&store)));
    Ok(())
}

/// A run with rotational nodal fields, per-frame beam section forces, and rotational histories.
fn with_beams() -> ExplicitResult {
    let mut r = base();
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for (k, f) in r.frames.iter_mut().enumerate() {
        let s = (k + 1) as f64;
        f.rotation = vec![[0.0; 3], [0.01 * s, -0.02 * s, 0.15 * s], [0.0, 0.0, 0.05 * s]];
        f.angular_velocity = vec![[0.0; 3], [1.5 * s, -2.5 * s, 12.0 * s], [0.0, 0.0, 4.0 * s]];
        if k != 1 {
            f.beams = vec![BeamFrame {
                label: 2,
                forces: BeamForces { axes: [axes; 2], ends: [[100.0 * s, 10.0, 0.0, 5.0, 0.0, -40.0], [100.0 * s, 10.0, 0.0, 5.0, 0.0, 0.0]] },
            }];
        }
    }
    let samples = r.history.time.len();
    r.history.constraint_moment = (0..samples).map(|i| [0.0, 0.0, -4.0 * i as f64]).collect();
    r.history.rotation = (0..samples).map(|i| vec![[0.0, 0.0, 0.01 * i as f64], [0.02 * i as f64, 0.0, 0.0]]).collect();
    r.history.angular_velocity = (0..samples).map(|i| vec![[0.0, 0.0, 0.5 * i as f64], [1.0 * i as f64, 0.0, 0.0]]).collect();
    r
}

/// A run with rotational nodal fields, per-frame shell section forces/stresses, and rotational histories.
fn with_shells() -> ExplicitResult {
    let mut r = with_beams();
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for (k, f) in r.frames.iter_mut().enumerate() {
        let s = (k + 1) as f64;
        if k != 1 {
            f.shells = vec![ShellFrame {
                label: 3,
                stress: ShellStress {
                    axes,
                    forces: vec![[10.0 * s, 2.0, 0.5, 1.0, 0.2, 0.1, 0.3, -0.4]; 3],
                    bottom: vec![[1e6 * s, 0.0, 0.0, 0.0, 0.0, 0.0]; 3],
                    middle: vec![[0.5e6 * s, 0.0, 0.0, 0.0, 0.0, 0.0]; 3],
                    top: vec![[-1e6 * s, 0.0, 0.0, 0.0, 0.0, 0.0]; 3],
                },
            }];
        }
    }
    r
}

#[test]
fn rotational_and_beam_fields_are_validated() {
    // Frame rotation and angular velocity must be both present or both empty.
    let mut only_rot = with_beams();
    only_rot.frames[0].angular_velocity.clear();
    assert!(invalid(&stored(&only_rot, Encoding::LOSSLESS)));

    let mut only_ang = with_beams();
    only_ang.frames[0].rotation.clear();
    assert!(invalid(&stored(&only_ang, Encoding::LOSSLESS)));

    // History rotation and angular velocity must be both present or both empty, with one entry per history node.
    let mut hist_only_rot = with_beams();
    hist_only_rot.history.angular_velocity.clear();
    assert!(invalid(&stored(&hist_only_rot, Encoding::LOSSLESS)));

    let mut hist_only_ang = with_beams();
    hist_only_ang.history.rotation.clear();
    assert!(invalid(&stored(&hist_only_ang, Encoding::LOSSLESS)));

    let mut hist_short_row = with_beams();
    hist_short_row.history.rotation[0].pop();
    assert!(invalid(&stored(&hist_short_row, Encoding::LOSSLESS)));

    // Beam labels must be unique per frame and belong to the solved elements.
    let mut dup_beam = with_beams();
    let first = dup_beam.frames[0].beams[0];
    dup_beam.frames[0].beams.push(first);
    assert!(invalid(&stored(&dup_beam, Encoding::LOSSLESS)));

    let mut unknown_beam = with_beams();
    unknown_beam.frames[0].beams[0].label = 999;
    assert!(invalid(&stored(&unknown_beam, Encoding::LOSSLESS)));

    // Shell labels must be unique per frame and belong to the solved elements.
    let mut dup_shell = with_shells();
    let first_shell = dup_shell.frames[0].shells[0].clone();
    dup_shell.frames[0].shells.push(first_shell);
    assert!(invalid(&stored(&dup_shell, Encoding::LOSSLESS)));

    let mut unknown_shell = with_shells();
    unknown_shell.frames[0].shells[0].label = 999;
    assert!(invalid(&stored(&unknown_shell, Encoding::LOSSLESS)));
}

/// Beams added arrays to the `explicit` kind (nodal rotation and angular velocity, section forces, constraint moment,
/// rotational histories), each written only when the run has it, and no new schema: a run stored without them (every run
/// stored before beams) has none of those arrays and reads with them empty, so older results keep opening.
#[test]
fn a_run_stored_without_beams_has_none_of_their_arrays_and_reads_with_them_empty() -> Result<(), Error> {
    let paths = ["frames/rotation", "frames/angular_velocity", "tables/history/constraint_moment"];
    let (old, new) = (stored(&base(), Encoding::LOSSLESS)?, stored(&with_beams(), Encoding::LOSSLESS)?);
    for path in paths {
        let at = key(STEP)?.join(path)?;
        assert!(Array::open(&old, &at).is_err(), "`{path}` in a run without beams");
        assert!(Array::open(&new, &at).is_ok(), "`{path}` in a run with beams");
    }
    let back = read_back(&old)?;
    assert!(back.frames.iter().all(|f| f.rotation.is_empty() && f.angular_velocity.is_empty() && f.beams.is_empty()));
    assert!(back.history.constraint_moment.is_empty() && back.history.rotation.is_empty() && back.history.angular_velocity.is_empty());
    assert_eq!(back, base());
    assert_eq!(explicit::SCHEMA, 1, "the added arrays are optional members: the schema of the kind does not change");
    Ok(())
}

/// A run with coupled reference points: summary, per-frame and history reference-point states.
fn with_reference_points() -> ExplicitResult {
    let mut r = with_shells();
    let frame_rp = |s: f64| {
        vec![
            ReferencePointFrame {
                displacement: [0.1 * s, -0.2 * s, 0.3 * s, 0.01 * s, -0.02 * s, 0.4 * s],
                velocity: [1.0 * s, -0.5 * s, 0.25 * s],
                angular_velocity: [0.0, 0.0, 2.5 * s],
                reaction: [10.0 * s, -20.0 * s, 5.0 * s, 1.0 * s, 2.0 * s, -3.0 * s],
            },
            ReferencePointFrame {
                displacement: [0.0, 0.0, 0.0, 0.5 * s, 0.0, 0.0],
                velocity: [0.0; 3],
                angular_velocity: [3.0 * s, 0.0, 0.0],
                reaction: [-10.0 * s, 0.0, 0.0, -4.0 * s, 0.0, 0.0],
            },
        ]
    };
    for (k, f) in r.frames.iter_mut().enumerate() {
        f.reference_points = frame_rp((k + 1) as f64);
    }
    let samples = r.history.time.len();
    r.history.reference_points = (0..samples).map(|i| frame_rp(0.5 * (i + 1) as f64)).collect();
    let end = frame_rp(3.0);
    r.reference_points = vec![
        ReferencePointResult {
            name: "Flywheel".into(),
            label: 99_999_998,
            mass: 16.0,
            center_of_mass: [1.05, 0.0, 0.0],
            displacement: end[0].displacement,
            velocity: end[0].velocity,
            angular_velocity: end[0].angular_velocity,
            reaction: end[0].reaction,
        },
        ReferencePointResult {
            name: "Pivot".into(),
            label: 99_999_999,
            mass: 4.5,
            center_of_mass: [0.5, -0.2, 0.0],
            displacement: end[1].displacement,
            velocity: end[1].velocity,
            angular_velocity: end[1].angular_velocity,
            reaction: end[1].reaction,
        },
    ];
    r
}

#[test]
fn reference_point_fields_are_validated_and_optional() -> Result<(), Error> {
    // Runs without reference points write none of the optional RP arrays and keep SCHEMA == 1.
    let paths = [
        "tables/reference_points/label",
        "tables/reference_points/name_offsets",
        "tables/reference_points/name_values",
        "tables/reference_points/mass",
        "tables/reference_points/center_of_mass",
        "tables/reference_points/displacement",
        "tables/reference_points/velocity",
        "tables/reference_points/angular_velocity",
        "tables/reference_points/reaction",
        "tables/frames/rp_displacement_offsets",
        "tables/frames/rp_displacement_values",
        "tables/frames/rp_velocity_offsets",
        "tables/frames/rp_velocity_values",
        "tables/frames/rp_angular_velocity_offsets",
        "tables/frames/rp_angular_velocity_values",
        "tables/frames/rp_reaction_offsets",
        "tables/frames/rp_reaction_values",
        "tables/history/rp_displacement_offsets",
        "tables/history/rp_displacement_values",
        "tables/history/rp_velocity_offsets",
        "tables/history/rp_velocity_values",
        "tables/history/rp_angular_velocity_offsets",
        "tables/history/rp_angular_velocity_values",
        "tables/history/rp_reaction_offsets",
        "tables/history/rp_reaction_values",
    ];
    let (old, new) = (stored(&base(), Encoding::LOSSLESS)?, stored(&with_reference_points(), Encoding::LOSSLESS)?);
    for path in paths {
        let at = key(STEP)?.join(path)?;
        assert!(Array::open(&old, &at).is_err(), "`{path}` in a run without reference points");
        assert!(Array::open(&new, &at).is_ok(), "`{path}` in a run with reference points");
    }
    let back = read_back(&old)?;
    assert!(back.reference_points.is_empty());
    assert!(back.frames.iter().all(|f| f.reference_points.is_empty()));
    assert!(back.history.reference_points.is_empty());
    assert_eq!(back, base());
    assert_eq!(explicit::SCHEMA, 1);

    // Duplicate RP name or label is refused.
    let mut dup_name = with_reference_points();
    dup_name.reference_points[1].name = dup_name.reference_points[0].name.clone();
    assert!(invalid(&stored(&dup_name, Encoding::LOSSLESS)));

    let mut dup_label = with_reference_points();
    dup_label.reference_points[1].label = dup_label.reference_points[0].label;
    assert!(invalid(&stored(&dup_label, Encoding::LOSSLESS)));

    // Frame and history RP counts must match summary RP count.
    let mut short_frame = with_reference_points();
    short_frame.frames[0].reference_points.pop();
    assert!(invalid(&stored(&short_frame, Encoding::LOSSLESS)));

    let mut short_hist = with_reference_points();
    short_hist.history.reference_points[0].pop();
    assert!(invalid(&stored(&short_hist, Encoding::LOSSLESS)));

    let mut short_hist_len = with_reference_points();
    short_hist_len.history.reference_points.pop();
    assert!(invalid(&stored(&short_hist_len, Encoding::LOSSLESS)));
    Ok(())
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    for r in [base(), empty(), with_beams(), with_shells(), with_reference_points()] {
        common::assert_bit_exact(SolvedRef::Explicit(&r));
    }
}
