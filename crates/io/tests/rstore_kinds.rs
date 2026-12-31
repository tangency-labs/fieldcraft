//! The dispatch by kind name: a result round trips through `write_solved` and `read_solved`; a name that does not
//! fit the result, an unknown kind and a newer schema are refused.

use fieldcraft_io::Error;
use fieldcraft_io::results::Solved;
use fieldcraft_io::rstore::Encoding;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::{explicit, kind_of, read_solved, static_, write_solved};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_model::ElementKind;
use fieldcraft_solver::{ElementStress, StaticResult, Stats, StepResult};

const BUDGET: u64 = 1 << 30;

fn key() -> Result<Key, Error> {
    Key::new("s-dispatch")
}

fn static_result() -> StaticResult {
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
        transient_coupled: None,
    }
}

#[test]
fn static_round_trips_by_its_kind() -> Result<(), Error> {
    let solved = Solved::Implicit(StepResult::Static(static_result()));
    let mut store = MemoryStore::new(BUDGET);
    let kind = kind_of(solved.as_ref());
    assert_eq!(kind, static_::KIND);
    let written = write_solved(&mut store, key()?, solved.as_ref(), kind, Encoding::LOSSLESS)?;
    assert_eq!((written.kind, written.schema), (static_::KIND, static_::BASE_SCHEMA));
    assert_eq!(read_solved(&store, key()?, written.kind, written.schema, &ReadBudget::new(BUDGET))?, solved);
    Ok(())
}

#[test]
fn transient_coupled_writes_schema_two_and_round_trips() -> Result<(), Error> {
    let mut r = static_result();
    r.temperature = Some(vec![300.0, 310.0, 320.0]);
    r.transient_coupled = Some(fieldcraft_solver::TransientCoupledHistory {
        frames: vec![
            fieldcraft_solver::TransientCoupledFrame {
                time: 0.0,
                displacement: vec![[0.0; 3]; 3],
                reaction: Vec::new(),
                reference_points: Vec::new(),
                temperature: vec![300.0, 300.0, 300.0],
                stress: Vec::new(),
            },
            fieldcraft_solver::TransientCoupledFrame {
                time: 1.0,
                displacement: r.displacement.clone(),
                reaction: vec![(0, [1.0, -2.0, 3.0])],
                reference_points: Vec::new(),
                temperature: vec![300.0, 310.0, 320.0],
                stress: Vec::new(),
            },
        ],
    });
    let solved = Solved::Implicit(StepResult::Static(r));
    let mut store = MemoryStore::new(BUDGET);
    let written = write_solved(&mut store, key()?, solved.as_ref(), static_::KIND, Encoding::LOSSLESS)?;
    assert_eq!((written.kind, written.schema), (static_::KIND, static_::SCHEMA));
    assert_eq!(read_solved(&store, key()?, written.kind, written.schema, &ReadBudget::new(BUDGET))?, solved);
    Ok(())
}

#[test]
fn a_kind_that_does_not_fit_the_result_is_refused() -> Result<(), Error> {
    let solved = Solved::Implicit(StepResult::Static(static_result()));
    let mut store = MemoryStore::new(BUDGET);
    for wrong in [explicit::EXPLICIT, explicit::IMPLICIT_DYNAMIC, "frequency", "made-up"] {
        let r = write_solved(&mut store, key()?, solved.as_ref(), wrong, Encoding::LOSSLESS);
        assert!(matches!(r, Err(Error::Invalid(_))), "{wrong}: {r:?}");
    }
    Ok(())
}

#[test]
fn unknown_kinds_and_newer_schemas_are_version_errors() -> Result<(), Error> {
    let solved = Solved::Implicit(StepResult::Static(static_result()));
    let mut store = MemoryStore::new(BUDGET);
    write_solved(&mut store, key()?, solved.as_ref(), static_::KIND, Encoding::LOSSLESS)?;
    assert!(matches!(read_solved(&store, key()?, "fluid.vortex", 1, &ReadBudget::new(BUDGET)), Err(Error::Version(_))));
    assert!(matches!(read_solved(&store, key()?, static_::KIND, static_::SCHEMA + 1, &ReadBudget::new(BUDGET)), Err(Error::Version(_))));
    Ok(())
}
