//! The `driven` kind on the results store: ports, S-matrices, β, absorbed shares and far fields read back bit for bit,
//! absent values included; a result its readers could not index is refused before anything is written.

mod common;

use fieldcraft_io::Error;
use fieldcraft_io::results::SolvedRef;
use fieldcraft_io::rstore::kinds::{check_solved, driven, kind_of};
use fieldcraft_solver::StepResult;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, FarFieldPoint, PatternPoint, PortMode};

fn port(port: u32) -> PortMode {
    PortMode { port, mode: "TE10".into(), width: 0.02286, height: 0.01016, cutoff: 6.557e9, next_cutoff: 1.3114e10 }
}

fn direction(theta: f64, directivity: Option<f64>) -> PatternPoint {
    PatternPoint { theta, phi: 0.25, e_theta: [1.0, -0.5], e_phi: [0.0, -0.0], directivity, cross_section: None }
}

/// Two ports and three frequencies: the second has a port below cutoff (no absorbed share), the third a far field
/// with a direction that has no directivity.
fn result() -> DrivenResult {
    let point = |frequency: f64, absorbed: Vec<Option<f64>>, far_field: Option<FarFieldPoint>| DrivenPoint {
        frequency,
        s: vec![vec![[0.01, -0.02], [0.99, 0.1]], vec![[0.99, 0.1], [-0.0, 1e-300]]],
        beta: vec![[150.0, 0.0], [0.0, -3.5]],
        absorbed,
        far_field,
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
        points: vec![DrivenPoint { frequency: 1e9, s: Vec::new(), beta: Vec::new(), absorbed: Vec::new(), far_field: None }],
        ..result()
    };
    for r in [result(), empty, unported] {
        let step = StepResult::Driven(r);
        assert_eq!(kind_of(SolvedRef::Implicit(&step)), driven::KIND);
        common::assert_bit_exact(SolvedRef::Implicit(&step));
    }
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
    refused("an infinite next cutoff", &|r| r.ports[1].next_cutoff = f64::INFINITY);
    refused("an S-parameter that is not a number", &|r| r.points[0].s[0][0] = [f64::NAN, 0.0]);
    refused("an infinite β", &|r| r.points[0].beta[0][1] = f64::INFINITY);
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
}
