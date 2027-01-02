//! Charged particles through electric and magnetic fields ([`fieldcraft_solver::beam`]) against closed forms.
//!
//! - **A fall between plates** from rest, at 1 kV and at 500 kV where the speed nears that of light: the energy
//!   q V and the time (J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, §12.2).
//! - **A turn in a uniform magnetic field**, p/(qB) in radius.
//! - **A cylindrical deflector**: the circle between concentric cylinders of a particle with the kinetic
//!   energy q V/(2 ln(b/a)).
//! - **A thin magnetic lens**, the paraxial focal length and turn of a coil's field on its axis: 1/f =
//!   (q/2p)² ∫B² dz and (q/2p) ∫B dz (H. Busch, Ann. Phys. 386:974–993, 1926), with ∫B² dz =
//!   3π(μ₀I)²/(32a) and ∫B dz = μ₀I for a thin loop of radius a.

mod gap;

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::beam::*;
use fieldcraft_solver::coils::Coil;
use fieldcraft_solver::electrostatic::{Conductor, Dielectric, ElectrostaticInput};
use fieldcraft_solver::{Error, Limits};
use gap::{at, close, grid, radius};

const ELECTRON: Particle = Particle { charge: -ELEMENTARY_CHARGE, mass: ELECTRON_MASS };

fn beam(conductors: Vec<Conductor>, section: Option<Extent>, sources: Vec<Source>) -> BeamInput {
    BeamInput {
        field: ElectrostaticInput { conductors, dielectrics: Vec::new(), section, region: None },
        particle: ELECTRON,
        sources,
        magnetic: [0.0; 3],
        coils: Vec::new(),
        steps_per_element: 20.0,
        max_steps: 10_000,
        path_points: 0,
    }
}

fn from(position: [f64; 3], direction: [f64; 3], voltage: f64) -> Source {
    Source { start: Start::Point(position), direction: Some(direction), voltage }
}

fn fly(m: &Model, i: &BeamInput) -> Vec<Track> {
    let r = solve_beam(m, i, &Limits::default()).unwrap();
    for t in &r.tracks {
        assert!(t.energy_error < 2e-3, "{t:?}");
        assert!(t.path.len() <= i.path_points, "{}", t.path.len());
    }
    r.tracks
}

/// The momentum of an electron that fell through a potential.
fn momentum(voltage: f64) -> f64 {
    let c = SPEED_OF_LIGHT;
    let energy = ELEMENTARY_CHARGE * voltage / c;
    (energy * (energy + 2.0 * ELECTRON_MASS * c)).sqrt()
}

#[test]
fn an_electron_falls_between_plates() {
    let gap = 0.01;
    let map = |[s, t]: [f64; 2]| [gap * s, 0.01 * t];
    let c = SPEED_OF_LIGHT;
    for (m, section) in [(grid([4, 3], None, map), Some(Extent::Thickness(1.0))), (grid([4, 3], Some(0.01), map), None)] {
        for volts in [1e3, 5e5] {
            let cathode = Source { start: Start::Surface("cathode".into()), direction: None, voltage: 0.0 };
            let tracks = fly(&m, &beam(vec![at("low", 0.0), at("high", volts)], section, vec![cathode]));
            assert_eq!(tracks.len(), 3);
            let a = ELEMENTARY_CHARGE * volts / (gap * ELECTRON_MASS);
            let time = c / a * ((1.0 + a * gap / (c * c)).powi(2) - 1.0).sqrt();
            for t in &tracks {
                assert_eq!(t.fate, Fate::Conductor(1));
                close(t.voltage, volts, 2e-4);
                close(t.time, time, 1e-3);
                close(t.end[0], gap, 1e-6);
                assert!((t.end[1] - t.start[1]).abs() < 1e-9 && t.velocity[0] > 0.0 && t.velocity[0] < c);
            }
        }
        // Against the field it turns back, and lands where it came from.
        let sent = Source { start: Start::Surface("cathode".into()), direction: None, voltage: 500.0 };
        for t in fly(&m, &beam(vec![at("low", 1000.0), at("high", 0.0)], section, vec![sent])) {
            assert_eq!(t.fate, Fate::Conductor(0));
            close(t.voltage, 500.0, 1e-3);
        }
    }
}

/// An electrode inside the field sends its particles to the side their direction points to, whichever element is first.
#[test]
fn a_surface_inside_the_field_sends_to_the_side_asked_for() {
    let mut m = grid([4, 2], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let middle = m.sets()["middle"].nodes.clone();
    let mut edges = Vec::new();
    for (l, e) in m.elements() {
        let sides = (1..=e.kind.edges().len() as u8).map(|edge| ElementEdge { element: *l, edge });
        edges.extend(sides.filter(|s| m.edge_nodes(*s).unwrap().iter().all(|n| middle.contains(n))));
    }
    m.add_set("filament", Set { edges, ..Set::default() }).unwrap();
    let held = || vec![at("low", 100.0), at("middle", 0.0), at("high", 100.0)];
    for (way, plate, x) in [(-1.0, 0, 0.0), (1.0, 2, 0.01)] {
        let sent = Source { start: Start::Surface("filament".into()), direction: Some([way, 0.0, 0.0]), voltage: 10.0 };
        let tracks = fly(&m, &beam(held(), Some(Extent::Thickness(1.0)), vec![sent]));
        assert_eq!(tracks.len(), 2);
        for t in &tracks {
            assert_eq!(t.fate, Fate::Conductor(plate), "{way}: {t:?}");
            assert!((t.end[0] - x).abs() < 1e-8, "{t:?}");
        }
    }
}

/// A wire of 10 mm along the axis of a wide drum stops a particle that passes its middle at 5 mm, though the steps are
/// 0.25 m long and none of their ends is in it; one at 20 mm flies by to the drum.
#[test]
fn a_thin_wire_on_the_axis_is_met() {
    let m = grid([1, 1], None, |[s, t]| [0.01 + 0.99 * s, t]);
    for (off, fate, end) in [(0.005, 0, 0.01), (0.02, 1, 1.0)] {
        let held = vec![at("low", 0.0), at("high", 0.0)];
        let input = beam(held, Some(Extent::Revolved), vec![from([0.45, 0.5, off], [-1.0, 0.0, 0.0], 100.0)]);
        let tracks = fly(&m, &BeamInput { steps_per_element: 4.0, ..input });
        assert_eq!(tracks[0].fate, Fate::Conductor(fate), "{:?}", tracks[0]);
        close(tracks[0].end[0].hypot(tracks[0].end[2]), end, 1e-6);
    }
}

/// In the space of an axisymmetric section, across its axis.
#[test]
fn a_magnetic_field_turns_an_electron_in_a_circle() {
    let m = grid([4, 2], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let start = [-0.003, 0.005, 0.0];
    let i = BeamInput {
        magnetic: [0.0, 0.01, 0.0],
        max_steps: 400,
        path_points: 50,
        ..beam(vec![at("high", 0.0)], Some(Extent::Revolved), vec![from(start, [0.0, 0.0, 2.0], 100.0)])
    };
    let t = &fly(&m, &i)[0];
    assert_eq!((t.fate, t.steps), (Fate::Flying, 400));
    let r = momentum(100.0) / (ELEMENTARY_CHARGE * 0.01);
    assert!(t.path.len() > 20);
    for x in &t.path {
        close((x[0] - start[0] - r).hypot(x[2]), r, 1e-3);
        assert!((x[1] - start[1]).abs() < 1e-12);
    }
    assert!(t.path.iter().any(|x| x[0] > start[0] + 1.9 * r));
    close(t.voltage, 100.0, 1e-9);
}

/// From rest in crossed fields an electron drifts in arches of 2mE/(qB²), its steps small beside its
/// turns from the first on.
#[test]
fn crossed_fields_lift_an_electron_from_rest_by_arches() {
    let m = grid([4, 3], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let (field, magnetic, steps) = (2e5, 1.0, 200);
    let i = BeamInput {
        magnetic: [0.0, 0.0, magnetic],
        max_steps: steps,
        path_points: 200,
        ..beam(vec![at("low", 0.0), at("high", field * 0.01)], Some(Extent::Thickness(1.0)), vec![from([0.004, 0.005, 0.0], [1.0, 0.0, 0.0], 0.0)])
    };
    let t = &solve_beam(&m, &i, &Limits::default()).unwrap().tracks[0];
    assert_eq!(t.fate, Fate::Flying);
    let turn = ELEMENTARY_CHARGE * magnetic / ELECTRON_MASS;
    assert!(t.time <= 1.001 * steps as f64 / (i.steps_per_element * turn), "{t:?}");
    let highest = t.path.iter().map(|x| x[0] - 0.004).fold(0.0, f64::max);
    close(highest, 2.0 * field / (magnetic * turn), 2e-2);
}

#[test]
fn a_cylindrical_deflector_leads_an_electron_round() {
    let (a, b) = (0.01, 0.02);
    let m = grid([8, 12], None, |[s, t]| {
        let (r, angle) = (radius(a, b, s), 0.5 * PI * t);
        [r * angle.cos(), r * angle.sin()]
    });
    let (volts, middle) = (100.0, 0.0145);
    let sent = from([middle, 1e-9, 0.0], [0.0, 1.0, 0.0], volts / (2.0 * (b / a).ln()));
    let t = &fly(&m, &beam(vec![at("low", volts), at("high", 0.0)], Some(Extent::Thickness(1.0)), vec![sent]))[0];
    assert_eq!(t.fate, Fate::Boundary);
    close(t.end[1], middle, 3e-3);
    assert!(t.end[0].abs() < 1e-3 * middle && t.velocity[1].abs() < 5e-3 * t.velocity[0].abs(), "{t:?}");
}

#[test]
fn a_coil_is_a_lens() {
    let (length, tube, a) = (0.6, 0.01, 0.02);
    let m = grid([2, 40], None, |[s, t]| [tube * s, length * (t - 0.5)]);
    let (volts, focus, off) = (1000.0, 4.0, 5e-4);
    let half = ELEMENTARY_CHARGE / (2.0 * momentum(volts));
    let turns = (32.0 * a / (3.0 * PI * focus)).sqrt() / half / VACUUM_PERMEABILITY;
    // The same from any side of the axis.
    let (s, c) = 0.7f64.sin_cos();
    let sources = [[off, 0.0], [off * c, off * s]].map(|[x, z]| from([x, -0.5 * length, z], [0.0, 1.0, 0.0], volts)).to_vec();
    let i = BeamInput {
        coils: vec![Coil::new([0.0; 3], [0.0, 1.0, 0.0], a, turns).unwrap()],
        ..beam(vec![at("high", 0.0)], Some(Extent::Revolved), sources)
    };
    for (t, before) in fly(&m, &i).iter().zip([0.0, 0.7]) {
        assert_eq!(t.fate, Fate::Boundary);
        let r = t.end[0].hypot(t.end[2]);
        let slope = (t.end[0] * t.velocity[0] + t.end[2] * t.velocity[2]) / (r * t.velocity[1]);
        close(-slope * focus / off, 1.0, 5e-3);
        close(r / off, 1.0 - 0.5 * length / focus, 1e-3);
        // An electron's charge turns it the other way from the current.
        close(before - t.end[2].atan2(t.end[0]), half * VACUUM_PERMEABILITY * turns, 1e-2);
    }
}

#[test]
fn a_flight_ends_on_what_is_in_its_way() {
    let plane = Some(Extent::Thickness(1.0));
    let m = grid([4, 2], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let sent = || vec![from([0.001, 0.002, 0.0], [1.0, 0.1, 0.0], 10.0)];
    // A thin electrode half-way.
    let i = beam(vec![at("low", 0.0), at("middle", 100.0), at("high", 200.0)], plane, sent());
    let t = &fly(&m, &i)[0];
    assert_eq!(t.fate, Fate::Conductor(1));
    close(t.end[0], 0.005, 1e-6);
    // A conductor and a dielectric with their insides meshed.
    let i = beam(vec![at("low", 0.0), at("outer", 100.0)], plane, sent());
    let t = &fly(&m, &i)[0];
    assert_eq!(t.fate, Fate::Conductor(1));
    close(t.end[0], 0.005, 1e-6);
    let mut i = beam(vec![at("low", 0.0), at("high", 100.0)], plane, sent());
    i.field.dielectrics = vec![Dielectric { set: "outer".into(), material: "Two".into() }];
    let t = &fly(&m, &i)[0];
    assert_eq!(t.fate, Fate::Dielectric(0));
    close(t.end[0], 0.005, 1e-6);
    // Nothing moves a particle at rest without a field.
    let rest = Source { start: Start::Point([0.001, 0.002, 0.0]), direction: None, voltage: 0.0 };
    let t = &fly(&m, &beam(vec![at("low", 0.0), at("high", 0.0)], plane, vec![rest.clone()]))[0];
    assert!(matches!(t.fate, Fate::Still) && t.end == t.start, "{t:?}");
    // A magnetic field alone does not move it either: the force is u × B, zero at rest.
    let mut i = beam(vec![at("low", 0.0), at("high", 0.0)], plane, vec![rest]);
    i.magnetic = [0.0, 0.0, 0.01];
    let t = &fly(&m, &i)[0];
    assert!(matches!(t.fate, Fate::Still) && t.end == t.start, "{t:?}");
}

/// Where four elements meet on a thin electrode, a way across next to their corner enters the one opposite, without a
/// side between the two: it lands on the electrode all the same.
#[test]
fn a_thin_electrode_is_met_next_to_a_corner() {
    let m = grid([2, 2], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let sent = vec![from([0.005 - 5e-8, 0.005 - 1e-7, 0.0], [1.0, 1.0, 0.0], 1.0)];
    let t = &fly(&m, &beam(vec![at("low", 0.0), at("middle", 0.0), at("high", 0.0)], Some(Extent::Thickness(1.0)), sent))[0];
    assert_eq!(t.fate, Fate::Conductor(1), "{t:?}");
    close(t.end[0], 0.005, 1e-4);
}

/// Elements a thousand times thinner than their neighbours do not lose a particle whose step goes over them.
#[test]
fn a_step_over_thin_elements_stays_in_the_mesh() {
    let places = [0.0, 1.0, 1.001, 1.002, 2.0];
    let m = grid([4, 1], None, |[s, t]| {
        let i = ((4.0 * s) as usize).min(3);
        [places[i] + (4.0 * s - i as f64) * (places[i + 1] - places[i]), t]
    });
    let held = vec![at("low", 0.0), at("high", 0.0)];
    let t = &fly(&m, &beam(held, Some(Extent::Thickness(1.0)), vec![from([0.99, 0.5, 0.0], [1.0, 0.0, 0.0], 10.0)]))[0];
    assert_eq!(t.fate, Fate::Conductor(1), "{t:?}");
    close(t.end[0], 2.0, 1e-6);
}

#[test]
fn a_beam_that_cannot_fly_is_refused() {
    let m = grid([2, 2], None, |[s, t]| [0.01 * s, 0.01 * t]);
    let good = beam(vec![at("low", 0.0), at("high", 100.0)], Some(Extent::Thickness(1.0)), vec![from([0.002, 0.002, 0.0], [1.0, 0.0, 0.0], 10.0)]);
    let source = |start, direction, voltage| BeamInput { sources: vec![Source { start, direction, voltage }], ..good.clone() };
    let inside = || Start::Point([0.002, 0.002, 0.0]);
    let mut filled = good.clone();
    filled.field.dielectrics = vec![Dielectric { set: "inner".into(), material: "Two".into() }];
    for i in [
        filled,
        source(inside(), None, 10.0),
        source(inside(), Some([0.0; 3]), 10.0),
        source(inside(), Some([1.0, 0.0, 0.0]), -1.0),
        source(Start::Point([0.02, 0.0, 0.0]), None, 0.0),
        source(Start::Point([f64::NAN; 3]), None, 0.0),
        source(Start::Point([0.002, 0.002, f64::NAN]), None, 0.0),
        source(Start::Surface("none".into()), None, 0.0),
        source(Start::Surface("inner".into()), None, 0.0),
        BeamInput { sources: Vec::new(), ..good.clone() },
        BeamInput { particle: Particle { charge: 0.0, ..ELECTRON }, ..good.clone() },
        BeamInput { particle: Particle { mass: 0.0, ..ELECTRON }, ..good.clone() },
        BeamInput { magnetic: [f64::NAN, 0.0, 0.0], ..good.clone() },
        BeamInput { steps_per_element: 0.0, ..good.clone() },
        BeamInput { max_steps: 0, ..good.clone() },
        BeamInput { path_points: 1, ..good.clone() },
        BeamInput { path_points: MAX_PATH_POINTS + 1, ..good.clone() },
    ] {
        let e = solve_beam(&m, &i, &Limits::default()).unwrap_err();
        assert!(!matches!(e, Error::Internal(_)), "{i:?}: {e}");
    }
}
