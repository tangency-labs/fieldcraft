//! The `driven` kind on the results store: ports, S-matrices, β, absorbed shares and far fields read back bit for bit,
//! absent values included; a result its readers could not index is refused before anything is written.

mod common;

use fieldcraft_io::Error;
use fieldcraft_io::results::SolvedRef;
use fieldcraft_io::rstore::kinds::{check_solved, driven, kind_of};
use fieldcraft_solver::StepResult;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::driven::{DrivenPoint, DrivenResult, FarFieldPoint, LUMPED, PatternPoint, PortMode};
use fieldcraft_solver::wall_loss::{LossyWalls, PortLosses, WallFace};

fn port(port: u32) -> PortMode {
    PortMode { port, mode: "TE10".into(), width: 0.02286, height: 0.01016, cutoff: Some(6.557e9), next_cutoff: Some(1.3114e10), resistance: None }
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
        beta: vec![Some([150.0, 0.0]), Some([0.0, -3.5])],
        absorbed,
        far_field,
        wall_losses: Vec::new(),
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
        walls: None,
    }
}

/// [`result`] with its wall losses on two conductors' three faces, the port below cutoff without any.
fn with_walls() -> DrivenResult {
    let mut r = result();
    let face = |element: u32, face: u8, conductor: u32| WallFace { element, face, conductor, area: 0.5 };
    r.walls = Some(LossyWalls { conductors: vec!["inner".into(), "outer".into()], faces: vec![face(3, 1, 0), face(3, 4, 1), face(9, 2, 1)] });
    for (i, p) in r.points.iter_mut().enumerate() {
        let losses = |scale: f64| Some(PortLosses { faces: vec![scale, 0.0, 3.0 * scale], radiated: 0.25 * scale });
        p.wall_losses = vec![losses(1e-4), if i == 1 { None } else { losses(2e-4) }];
    }
    r
}

/// Without a good conductor the losses are none, which is not the same as not asked for.
fn without_conductors() -> DrivenResult {
    let mut r = result();
    r.walls = Some(LossyWalls::default());
    for p in &mut r.points {
        p.wall_losses = vec![Some(PortLosses::default()), None];
    }
    r
}

#[test]
fn driven_round_trips_bit_for_bit_with_every_array_read() {
    let empty = DrivenResult { ports: Vec::new(), points: Vec::new(), warnings: Vec::new(), ..result() };
    let unported = DrivenResult {
        ports: Vec::new(),
        points: vec![DrivenPoint { frequency: 1e9, s: Vec::new(), beta: Vec::new(), absorbed: Vec::new(), far_field: None, wall_losses: Vec::new() }],
        ..result()
    };
    for r in [result(), empty, unported, with_walls(), without_conductors()] {
        let step = StepResult::Driven(r);
        assert_eq!(kind_of(SolvedRef::Implicit(&step)), driven::KIND);
        common::assert_bit_exact(SolvedRef::Implicit(&step));
        // The codec the bits are compared in leaves the wall losses out: compared whole.
        let fieldcraft_io::results::Solved::Implicit(back) = common::round_trip(SolvedRef::Implicit(&step)).unwrap() else {
            panic!("a driven result reads back as another")
        };
        assert_eq!(back, step);
    }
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
    assert_eq!((driven::schema(&result()), driven::schema(&with_lumped())), (1, driven::SCHEMA));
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
    let walls = |f: fn(&mut DrivenResult)| {
        move |r: &mut DrivenResult| {
            *r = with_walls();
            f(r);
        }
    };
    refused("wall losses without their walls", &walls(|r| r.walls = None));
    refused("walls without their losses", &walls(|r| r.points[1].wall_losses.clear()));
    refused("a wall loss short", &walls(|r| r.points[0].wall_losses[0].as_mut().unwrap().faces.truncate(2)));
    refused("a wall loss that is not a number", &walls(|r| r.points[0].wall_losses[0].as_mut().unwrap().faces[1] = f64::NAN));
    refused("an infinite radiated share", &walls(|r| r.points[0].wall_losses[1].as_mut().unwrap().radiated = f64::INFINITY));
    refused("a face on no conductor", &walls(|r| r.walls.as_mut().unwrap().faces[0].conductor = 2));
    refused("a face without an area", &walls(|r| r.walls.as_mut().unwrap().faces[0].area = 0.0));
    refused("far fields with different directions", &|r| {
        r.points[0].far_field = Some(FarFieldPoint { power: 1.0, pattern: vec![direction(0.5, None)] });
    });
}
