//! The `driven` kind on the results store: ports, S-matrices, β, absorbed shares and far fields read back bit for bit,
//! absent values included; a result its readers could not index is refused before anything is written.

mod common;

use fieldcraft_io::Error;
use fieldcraft_io::results::SolvedRef;
use fieldcraft_io::rstore::kinds::{check_solved, driven, kind_of};
use fieldcraft_solver::StepResult;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, FarFieldPoint, LUMPED, PatternPoint, PortFarField, PortMode};

fn port(port: u32) -> PortMode {
    PortMode { port, mode: "TE10".into(), width: 0.02286, height: 0.01016, cutoff: Some(6.557e9), next_cutoff: Some(1.3114e10), resistance: None }
}

fn direction(theta: f64, directivity: Option<f64>) -> PatternPoint {
    PatternPoint { theta, phi: 0.25, e_theta: [1.0, -0.5], e_phi: [0.0, -0.0], directivity, cross_section: None, gain: None, realized_gain: None }
}

/// Two ports and three frequencies: the second has a port below cutoff (no absorbed share), the third a far field
/// with a direction that has no directivity.
fn result() -> DrivenResult {
    let point = |frequency: f64, absorbed: Vec<Option<f64>>, far_field: Option<FarFieldPoint>| DrivenPoint {
        frequency,
        s: vec![vec![[0.01, -0.02], [0.99, 0.1]], vec![[0.99, 0.1], [-0.0, 1e-300]]],
        beta: vec![Some([150.0, 0.0]), Some([0.0, -3.5])],
        absorbed,
        far_field,
        port_far_fields: None,
    };
    let far_field = FarFieldPoint { power: 1e-3, pattern: vec![direction(0.5, Some(1.5)), direction(1.0, None)] };
    DrivenResult {
        step: "Sweep".into(),
        ports: vec![port(1), port(2)],
        points: vec![
            point(8e9, vec![Some(1e-4), Some(2e-4)], None),
            point(9e9, vec![Some(1e-4), None], None),
            point(1e10, vec![Some(0.0), Some(-0.0)], Some(far_field)),
        ],
        order: 2,
        stats: Stats { dofs: 120, equations: 100, factor_entries: 900, lanczos_vectors: 0 },
        warnings: vec!["a warning".into()],
    }
}

#[test]
fn driven_round_trips_bit_for_bit_with_every_array_read() {
    let empty = DrivenResult { ports: Vec::new(), points: Vec::new(), warnings: Vec::new(), ..result() };
    let unported = DrivenResult {
        ports: Vec::new(),
        points: vec![DrivenPoint { frequency: 1e9, s: Vec::new(), beta: Vec::new(), absorbed: Vec::new(), far_field: None, port_far_fields: None }],
        ..result()
    };
    for r in [result(), empty, unported] {
        let step = StepResult::Driven(r);
        assert_eq!(kind_of(SolvedRef::Implicit(&step)), driven::KIND);
        common::assert_bit_exact(SolvedRef::Implicit(&step));
    }
}

/// A driven result with a far field in `results.bin`, the encoding before format 7, opens as it was: the gains a
/// port-driven far field adds to a direction are no part of those bytes.
#[test]
fn a_legacy_far_field_opens_as_it_was() {
    use fieldcraft_io::results::legacy::{Decoded, decode};
    use fieldcraft_io::results::{Solved, StoredRef};
    let step = StepResult::Driven(result());
    let bytes = common::legacy::encode(&[(step.step(), StoredRef { definition: [7; 32], result: SolvedRef::Implicit(&step) })]).unwrap();
    let Ok(Decoded::Results(stored)) = decode(&bytes) else { panic!("{:?}", decode(&bytes).err()) };
    let [stored] = stored.as_slice() else { panic!("one result") };
    let Solved::Implicit(read) = &stored.result else { panic!("an implicit result") };
    assert_eq!(read, &step);
}

/// Port 1 propagates with a field and gains; port 2 is below cutoff with no field; every frequency has both.
fn port_far_fields() -> DrivenResult {
    let mut r = result();
    let port_field = |port, power, gain| PortFarField {
        port,
        far_field: Some(FarFieldPoint {
            power,
            pattern: vec![PatternPoint { gain: Some(gain), realized_gain: Some(gain * 0.75), ..direction(0.5, Some(1.5)) }],
        }),
    };
    for point in &mut r.points {
        point.far_field = None;
        point.port_far_fields = Some(vec![port_field(1, 1e-3, 1.25), PortFarField { port: 2, far_field: None }]);
    }
    assert_eq!(driven::schema(&r), driven::PORT_FAR_FIELD_SCHEMA);
    r
}

/// Port 1 with a second mode: `r`'s first row, column and far field again under another name.
fn with_two_modes(mut r: DrivenResult) -> DrivenResult {
    r.ports[0].mode = "TEM even".into();
    r.ports.insert(1, PortMode { mode: "TEM odd".into(), ..port(1) });
    for p in &mut r.points {
        for row in &mut p.s {
            row.insert(1, [0.25, row[0][1]]);
        }
        p.s.insert(1, p.s[0].iter().map(|[re, im]| [re + 0.5, *im]).collect());
        p.beta.insert(1, p.beta[0]);
        p.absorbed.insert(1, Some(0.125));
        if let Some(fields) = &mut p.port_far_fields {
            let mut odd = fields[0].clone();
            odd.far_field.as_mut().unwrap().power = 2e-3;
            fields.insert(1, odd);
        }
    }
    r
}

/// A port of two modes reads back row by row with and without port far fields, under a schema older versions leave
/// out; a result whose ports have one mode each keeps its own.
#[test]
fn a_port_of_two_modes_reads_back() {
    for one in [result(), port_far_fields()] {
        let two = with_two_modes(one.clone());
        assert!(driven::schema(&one) < driven::SCHEMA);
        assert_eq!((driven::schema(&two), two.mode_numbers()), (driven::SCHEMA, Some(vec![1, 2, 1])));
        common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Driven(two)));
    }
}

#[test]
fn modes_a_reader_could_not_tell_apart_are_refused() {
    let refused = |what: &str, f: &dyn Fn(&mut DrivenResult)| {
        let mut bad = with_two_modes(port_far_fields());
        f(&mut bad);
        let e = common::round_trip(SolvedRef::Implicit(&StepResult::Driven(bad)));
        assert!(matches!(e, Err(Error::Invalid(_))), "{what}: {e:?}");
    };
    refused("two modes of one name", &|r| r.ports[1].mode = "TEM even".into());
    refused("a port's modes apart", &|r| r.ports.swap(1, 2));
    refused("a far field a mode short", &|r| {
        r.points[0].port_far_fields.as_mut().unwrap().remove(1);
    });
    refused("a lumped port of two rows", &|r| {
        for m in &mut r.ports[..2] {
            *m = PortMode { mode: LUMPED.into(), cutoff: None, next_cutoff: None, resistance: Some(50.0), ..port(1) };
        }
        for p in &mut r.points {
            (p.beta[0], p.beta[1]) = (None, None);
        }
    });
}

#[test]
fn port_far_fields_round_trip_with_gain_and_cutoff_absence() {
    common::assert_bit_exact(SolvedRef::Implicit(&StepResult::Driven(port_far_fields())));
}

/// The result with port 2 a lumped one.
fn with_lumped() -> DrivenResult {
    let mut r = result();
    r.ports[1] = PortMode { mode: LUMPED.into(), cutoff: None, next_cutoff: None, resistance: Some(50.0), ..port(2) };
    for p in &mut r.points {
        p.beta[1] = None;
    }
    r
}

/// A lumped port reads back with its resistance, no cutoff and no β, under a schema of its own, so a version that
/// knows modes only leaves the step out instead of misreading it; a result without one keeps schema 1.
#[test]
fn a_lumped_port_reads_back() {
    assert_eq!((driven::schema(&result()), driven::schema(&with_lumped())), (1, driven::LUMPED_SCHEMA));
    let step = StepResult::Driven(with_lumped());
    common::assert_bit_exact(SolvedRef::Implicit(&step));
}

/// Each result its readers could not index is refused by the kind's check, which `write_solved` runs first.
#[test]
fn a_driven_result_readers_could_not_index_is_refused() {
    let refused = |what: &str, f: &dyn Fn(&mut DrivenResult)| {
        let mut bad = result();
        f(&mut bad);
        let step = StepResult::Driven(bad);
        let e = check_solved(SolvedRef::Implicit(&step));
        assert!(matches!(e, Err(Error::Invalid(_))), "{what}: {e:?}");
        let e = common::round_trip(SolvedRef::Implicit(&step));
        assert!(matches!(e, Err(Error::Invalid(_))), "{what} is written: {e:?}");
    };
    refused("an S-matrix a row short", &|r| {
        r.points[0].s.pop();
    });
    refused("an S-matrix row too long", &|r| r.points[0].s[0].push([0.0; 2]));
    refused("no β", &|r| r.points[0].beta.clear());
    refused("an absorbed share short", &|r| {
        r.points[0].absorbed.pop();
    });
    refused("a frequency that is not a number", &|r| r.points[0].frequency = f64::NAN);
    refused("a negative frequency", &|r| r.points[0].frequency = -1.0);
    refused("frequencies out of order", &|r| r.points.swap(0, 1));
    refused("ports out of order", &|r| r.ports.swap(0, 1));
    refused("a port width that is not a number", &|r| r.ports[0].width = f64::NAN);
    refused("an infinite next cutoff", &|r| r.ports[1].next_cutoff = Some(f64::INFINITY));
    refused("an S-parameter that is not a number", &|r| r.points[0].s[0][0] = [f64::NAN, 0.0]);
    refused("an infinite β", &|r| r.points[0].beta[0] = Some([150.0, f64::INFINITY]));
    refused("a mode without its cutoff", &|r| r.ports[0].cutoff = None);
    refused("a mode without its β", &|r| r.points[0].beta[0] = None);
    refused("a mode with a resistance", &|r| r.ports[0].resistance = Some(50.0));
    refused("a lumped port without a resistance", &|r| {
        *r = with_lumped();
        r.ports[1].resistance = None;
    });
    refused("a lumped port of no resistance", &|r| {
        *r = with_lumped();
        r.ports[1].resistance = Some(0.0);
    });
    refused("a lumped port with a β", &|r| {
        *r = with_lumped();
        r.points[0].beta[1] = Some([1.0, 0.0]);
    });
    refused("an absorbed share that is not a number", &|r| r.points[0].absorbed[0] = Some(f64::NAN));
    let far_field = |f: fn(&mut FarFieldPoint)| {
        move |r: &mut DrivenResult| {
            if let Some(p) = r.points[2].far_field.as_mut() {
                f(p);
            }
        }
    };
    refused("a far-field θ that is not a number", &far_field(|p| p.pattern[0].theta = f64::NAN));
    refused("an infinite far-field φ", &far_field(|p| p.pattern[0].phi = f64::INFINITY));
    refused("a far-field E_θ that is not a number", &far_field(|p| p.pattern[0].e_theta = [0.0, f64::NAN]));
    refused("a directivity that is not a number", &far_field(|p| p.pattern[1].directivity = Some(f64::NAN)));
    refused("a far-field power that is not a number", &far_field(|p| p.power = f64::NAN));
    refused("far fields with different directions", &|r| {
        r.points[0].far_field = Some(FarFieldPoint { power: 1.0, pattern: vec![direction(0.5, None)] });
    });
    // Its table has no column for them: refused, not dropped.
    refused("a source far field with a gain", &|r| {
        r.points[2].far_field.as_mut().unwrap().pattern[0].gain = Some(1.0);
    });
    refused("missing port far fields at a frequency", &|r| {
        r.points[0].port_far_fields = Some(vec![
            PortFarField { port: 1, far_field: Some(FarFieldPoint { power: 1.0, pattern: vec![direction(0.5, Some(1.0))] }) },
            PortFarField { port: 2, far_field: None },
        ]);
    });
    let refused_port = |what: &str, f: &dyn Fn(&mut DrivenResult)| {
        let mut bad = port_far_fields();
        f(&mut bad);
        let step = StepResult::Driven(bad);
        let e = check_solved(SolvedRef::Implicit(&step));
        assert!(matches!(e, Err(Error::Invalid(_))), "{what}: {e:?}");
        let e = common::round_trip(SolvedRef::Implicit(&step));
        assert!(matches!(e, Err(Error::Invalid(_))), "{what} is written: {e:?}");
    };
    refused_port("port far fields out of port order", &|r| {
        r.points[0].port_far_fields.as_mut().unwrap().swap(0, 1);
    });
    refused_port("a propagating port without a far field", &|r| {
        r.points[0].port_far_fields.as_mut().unwrap()[0].far_field = None;
    });
    refused_port("a below-cutoff port with a far field", &|r| {
        r.points[0].port_far_fields.as_mut().unwrap()[1].far_field = Some(FarFieldPoint { power: 1.0, pattern: vec![direction(0.5, Some(1.0))] });
    });
    refused_port("a port gain that is not a number", &|r| {
        let Some(far_field) = r.points[0].port_far_fields.as_mut().unwrap()[0].far_field.as_mut() else {
            return;
        };
        far_field.pattern[0].gain = Some(f64::NAN);
    });
    refused_port("an infinite realized gain", &|r| {
        let Some(far_field) = r.points[0].port_far_fields.as_mut().unwrap()[0].far_field.as_mut() else {
            return;
        };
        far_field.pattern[0].realized_gain = Some(f64::INFINITY);
    });
    refused_port("a source and a port far field at one frequency", &|r| {
        r.points[2].far_field = Some(FarFieldPoint { power: 1.0, pattern: vec![direction(0.5, Some(1.5))] });
    });
    refused_port("a port far field with no ports", &|r| {
        *r = DrivenResult {
            ports: Vec::new(),
            points: vec![DrivenPoint {
                frequency: 1e9,
                s: Vec::new(),
                beta: Vec::new(),
                absorbed: Vec::new(),
                far_field: None,
                port_far_fields: Some(Vec::new()),
            }],
            ..result()
        };
    });
}

/// A result with port far fields whose `port_points` table is missing or corrupt is refused when read, not indexed past.
#[test]
fn port_far_field_tables_are_required_and_validated() {
    use fieldcraft_io::rstore::kinds::{read_solved, write_solved};
    use fieldcraft_io::rstore::{Encoding, ReadBudget};
    use fieldcraft_io::store::{Key, MemoryStore, WriteStore};

    const BUDGET: u64 = 1 << 30;
    for (r, schema) in [(port_far_fields(), driven::PORT_FAR_FIELD_SCHEMA), (with_two_modes(port_far_fields()), driven::SCHEMA)] {
        let step = StepResult::Driven(r);
        let stored = || {
            let mut store = MemoryStore::new(BUDGET);
            let w = write_solved(&mut store, Key::new("s-port").unwrap(), SolvedRef::Implicit(&step), driven::KIND, Encoding::LOSSLESS).unwrap();
            assert_eq!((w.kind, w.schema), (driven::KIND, schema));
            store
        };
        let read = |store: &MemoryStore| read_solved(store, Key::new("s-port").unwrap(), driven::KIND, schema, &ReadBudget::new(BUDGET));

        let mut missing = stored();
        missing.erase_prefix(&Key::new("s-port/tables/port_points").unwrap()).unwrap();
        assert!(read(&missing).is_err(), "the port table is missing");

        let mut garbage = stored();
        let meta = Key::new("s-port/tables/port_points/far_field_present/zarr.json").unwrap();
        garbage.set(&meta, b"not zarr metadata").unwrap();
        assert!(read(&garbage).is_err(), "the port table metadata is garbage");
    }
}
