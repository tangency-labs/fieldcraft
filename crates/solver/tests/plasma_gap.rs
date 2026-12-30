//! `solve_plasma_gap` against the theory of currents and sheaths between plates.

use std::f64::consts::PI;

use fieldcraft_model::{SPEED_OF_LIGHT, VACUUM_PERMITTIVITY};
use fieldcraft_solver::Error;
use fieldcraft_solver::beam::{ELECTRON_MASS, ELEMENTARY_CHARGE, Particle};
use fieldcraft_solver::plasma_gap::{Emitter, GapInput, MAX_EMITTERS, Plate, solve_plasma_gap};

const ELECTRON: Particle = Particle { charge: -ELEMENTARY_CHARGE, mass: ELECTRON_MASS };

/// An ion of so many electrons' mass: a light one, to be there soon.
fn ion(mass: f64) -> Particle {
    Particle { charge: ELEMENTARY_CHARGE, mass: mass * ELECTRON_MASS }
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} against {want}");
}

/// The largest current of cold particles of a mass: C. D. Child, Phys. Rev. 32:492, 1911; I. Langmuir,
/// Phys. Rev. 2:450, 1913.
fn child(voltage: f64, gap: f64, mass: f64) -> f64 {
    4.0 / 9.0 * VACUUM_PERMITTIVITY * (2.0 * ELEMENTARY_CHARGE / mass).sqrt() * voltage.powf(1.5) / (gap * gap)
}

/// The time that a particle of a mass takes across a gap whose current is Child's.
fn transit(voltage: f64, gap: f64, mass: f64) -> f64 {
    3.0 * gap / (2.0 * ELEMENTARY_CHARGE * voltage / mass).sqrt()
}

fn cold(plate: Plate, particle: Particle, per_step: usize) -> Emitter {
    Emitter { plate, particle, current: None, temperature: 0.05, per_step }
}

fn diode() -> GapInput {
    let (gap, voltage) = (0.01, 1000.0);
    GapInput {
        gap,
        voltage: Some(voltage),
        emitters: vec![cold(Plate::Left, ELECTRON, 10)],
        duration: 6.0 * transit(voltage, gap, ELECTRON_MASS),
        steps: 3000,
        cells: 200,
        average: 0.5,
    }
}

#[test]
fn space_charge_limits_the_current_to_childs() {
    let i = diode();
    let want = child(1000.0, i.gap, ELECTRON_MASS);
    let r = solve_plasma_gap(&i).unwrap();
    close(r.flows[0].landed[1], -want, 1.5e-2);
    close(r.flows[0].emitted, -want, 1.5e-2);
    assert_eq!(r.flows[0].landed[0], 0.0);
    close(r.flows[0].energy[1].unwrap(), 1000.0 * ELEMENTARY_CHARGE, 5e-3);
    for (x, p) in r.position.iter().zip(&r.potential) {
        let theory = 1000.0 * (x / i.gap).powf(4.0 / 3.0);
        assert!((p - theory).abs() < 5.0, "{p} against {theory} at {x}");
    }
    assert!(r.plasma_step < 0.2, "{}", r.plasma_step);

    // The same from the other plate.
    let turned = GapInput { voltage: Some(-1000.0), emitters: vec![cold(Plate::Right, ELECTRON, 10)], ..i };
    let t = solve_plasma_gap(&turned).unwrap();
    close(t.flows[0].landed[0], r.flows[0].landed[1], 5e-3);
}

/// Ions from the anode let 1.865 times as many electrons through: I. Langmuir, *The interaction of electron
/// and positive ion space charges in cathode sheaths*, Phys. Rev. 33:954, 1929.
#[test]
fn ions_from_the_anode_let_more_electrons_through() {
    let mass = 16.0;
    let mut i = diode();
    i.emitters.push(cold(Plate::Right, ion(mass), 5));
    i.duration = 16.0 * transit(1000.0, i.gap, ELECTRON_MASS);
    i.steps = 5000;
    i.cells = 300;
    let r = solve_plasma_gap(&i).unwrap();
    let want = child(1000.0, i.gap, ELECTRON_MASS);
    close(r.flows[0].landed[1], -1.865 * want, 2e-2);
    // The two are as the roots of the masses.
    close(r.flows[1].landed[0], 1.865 * want / mass.sqrt(), 2e-2);
}

/// The distance from the minimum of the potential to where it is `eta` temperatures higher, in units of
/// √(ε₀T/(2en)), n the density of what passes the minimum: towards the anode, or back to the cathode.
fn langmuir(eta: f64, anode: bool) -> f64 {
    // Twice the integral of the density over the potential.
    let field = |s: f64| {
        let line = 2.0 * s / PI.sqrt();
        if s < 1e-3 {
            s * s * (1.0 + if anode { -2.0 } else { 2.0 } / 3.0 * line)
        } else if anode {
            libm::exp(s * s) * libm::erfc(s) + line - 1.0
        } else {
            libm::exp(s * s) * (1.0 + libm::erf(s)) - 1.0 - line
        }
    };
    let n = 2000;
    let step = eta.sqrt() / f64::from(n);
    (0..n).map(|k| (f64::from(k) + 0.5) * step).map(|s| 2.0 * s / field(s).sqrt() * step).sum()
}

/// A hot cathode that emits five times Child's current: some of it turns back at a minimum of the potential.
/// I. Langmuir, *The effect of space charge and initial velocities on the potential distribution and
/// thermionic current between parallel plane electrodes*, Phys. Rev. 21:419, 1923.
#[test]
fn a_hot_cathode_has_a_potential_minimum() {
    let (gap, voltage, temperature) = (0.001, 20.0, 1.0);
    let supply = 5.0 * child(voltage, gap, ELECTRON_MASS);
    // For a minimum `depth` temperatures deep: its place, and the gap that has it.
    let of = |depth: f64| {
        let density = supply * libm::exp(-depth) / ELEMENTARY_CHARGE * (PI * ELECTRON_MASS / (2.0 * ELEMENTARY_CHARGE * temperature)).sqrt();
        let unit = (VACUUM_PERMITTIVITY * temperature / (2.0 * ELEMENTARY_CHARGE * density)).sqrt();
        let at = langmuir(depth, false) * unit;
        (at, at + langmuir(voltage / temperature + depth, true) * unit)
    };
    let (mut low, mut high) = (0.0, 10.0);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if of(middle).1 < gap { low = middle } else { high = middle }
    }
    let i = GapInput {
        gap,
        voltage: Some(voltage),
        emitters: vec![Emitter { plate: Plate::Left, particle: ELECTRON, current: Some(supply), temperature, per_step: 20 }],
        duration: 10.0 * transit(voltage, gap, ELECTRON_MASS),
        steps: 4000,
        cells: 200,
        average: 0.5,
    };
    let r = solve_plasma_gap(&i).unwrap();
    let f = &r.flows[0];
    close(f.emitted, -supply, 1e-2);
    close(f.landed[1], -supply * libm::exp(-low), 1e-2);
    close(f.landed[0] + f.landed[1], -supply, 1e-2);
    let (x, least) = r.position.iter().zip(&r.potential).fold((0.0, 0.0), |m, (x, p)| if *p < m.1 { (*x, *p) } else { m });
    close(least, -low * temperature, 2e-2);
    assert!((x - of(low).0).abs() < 2.0 * gap / 200.0, "{x} against {}", of(low).0);
}

/// A plate that sends out a plasma, before one that floats: the ions all land there, and as many electrons
/// get past its potential, T ln(Jᵢ/Jₑ). Between the two sheaths the densities of the particles that a
/// Maxwellian source gives balance (L. A. Schwager, C. K. Birdsall, *Collector and source sheaths of a
/// finite ion temperature plasma*, Phys. Fluids B 2:1057, 1990).
#[test]
fn a_floating_plate_repels_the_electrons_that_the_ions_cannot_balance() {
    let (mass, temperature, share, density) = (40.0, 2.0, 0.12, 1e15);
    let speed = |m: f64| (2.0 * ELEMENTARY_CHARGE * temperature / (PI * m)).sqrt();
    let electrons = ELEMENTARY_CHARGE * density * speed(ELECTRON_MASS);
    let debye = (VACUUM_PERMITTIVITY * temperature / (ELEMENTARY_CHARGE * density)).sqrt();
    let frequency = (density * ELEMENTARY_CHARGE / VACUUM_PERMITTIVITY * ELEMENTARY_CHARGE / ELECTRON_MASS).sqrt();
    let gap = 30.0 * debye;
    let duration = 8.0 * gap / (ELEMENTARY_CHARGE * temperature / (mass * ELECTRON_MASS)).sqrt();
    let source = |particle, current, per_step| Emitter { plate: Plate::Left, particle, current: Some(current), temperature, per_step };
    let i = GapInput {
        gap,
        voltage: None,
        emitters: vec![source(ELECTRON, electrons, 20), source(ion(mass), share * electrons, 4)],
        duration,
        steps: (duration * frequency / 0.15) as usize,
        cells: 120,
        average: 0.5,
    };
    let r = solve_plasma_gap(&i).unwrap();
    let wall = temperature * libm::log(share);
    close(*r.potential.last().unwrap(), wall, 2e-2);
    close(r.flows[1].landed[1], share * electrons, 1e-2);
    close(r.flows[0].landed[1], -share * electrons, 1e-2);
    // A flux's mean energy along x is T, and the ions gain the wall's potential.
    close(r.flows[1].energy[1].unwrap(), (temperature - wall) * ELEMENTARY_CHARGE, 2e-2);

    // Where the electrons, sent back by the wall in part, balance the ions, sped up from the plate.
    let excess = |p: f64| {
        let e = libm::exp(p / temperature) * (1.0 + libm::erf(((p - wall) / temperature).sqrt()));
        share * mass.sqrt() * libm::exp(-p / temperature) * libm::erfc((-p / temperature).sqrt()) - e
    };
    let (mut low, mut high) = (wall, 0.0);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if excess(middle) > 0.0 { low = middle } else { high = middle }
    }
    let plateau = r.potential[40..80].iter().sum::<f64>() / 40.0;
    close(plateau, low, 4e-2);
    assert!(r.debye_cell < 0.5, "{}", r.debye_cell);
}

#[test]
fn fast_electrons_grow_heavy() {
    let voltage = 5e5;
    let gap = 0.1;
    let i = GapInput {
        gap,
        voltage: Some(voltage),
        emitters: vec![Emitter { current: Some(1.0), ..cold(Plate::Left, ELECTRON, 10) }],
        duration: 5.0 * gap / SPEED_OF_LIGHT,
        steps: 2000,
        cells: 100,
        average: 0.4,
    };
    let r = solve_plasma_gap(&i).unwrap();
    close(r.flows[0].energy[1].unwrap(), voltage * ELEMENTARY_CHARGE, 1e-3);
    // J = nev, v from its energy half way.
    let gamma = 1.0 + 0.5 * voltage * ELEMENTARY_CHARGE / (ELECTRON_MASS * SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    let speed = SPEED_OF_LIGHT * (1.0 - 1.0 / (gamma * gamma)).sqrt();
    close(r.flows[0].density[50], 1.0 / (ELEMENTARY_CHARGE * speed), 1e-2);
}

/// So short a time that nothing is sent: the density is none, whatever the size of a cell.
#[test]
fn an_empty_gap_has_no_density() {
    let sent = Emitter { temperature: 1.0, ..cold(Plate::Left, ELECTRON, 1) };
    let i = GapInput { gap: 1e-300, voltage: Some(0.0), emitters: vec![sent], duration: 1e-307, steps: 10, cells: 100, average: 0.5 };
    let r = solve_plasma_gap(&i).unwrap();
    assert!(r.debye_cell == 0.0 && r.flows[0].density.iter().all(|d| *d == 0.0), "{} {:?}", r.debye_cell, r.flows[0].density);
}

#[test]
fn what_is_no_gap_is_refused() {
    let good = GapInput { steps: 300, cells: 20, ..diode() };
    solve_plasma_gap(&good).unwrap();
    let of = |m: Emitter| GapInput { emitters: vec![m], ..good.clone() };
    let m = good.emitters[0];
    for i in [
        GapInput { gap: 0.0, ..good.clone() },
        GapInput { gap: 1e-300, ..good.clone() },
        GapInput { voltage: Some(f64::NAN), ..good.clone() },
        GapInput { voltage: Some(f64::MAX), ..good.clone() },
        GapInput { duration: f64::INFINITY, ..good.clone() },
        GapInput { steps: 1, ..good.clone() },
        GapInput { steps: usize::MAX, ..good.clone() },
        GapInput { cells: 1, ..good.clone() },
        GapInput { cells: usize::MAX, ..good.clone() },
        GapInput { average: 0.0, ..good.clone() },
        GapInput { average: 1.5, ..good.clone() },
        GapInput { emitters: Vec::new(), ..good.clone() },
        GapInput { emitters: vec![m; 2], ..good.clone() },
        GapInput { emitters: vec![Emitter { current: Some(1.0), ..m }; MAX_EMITTERS + 1], ..good.clone() },
        of(Emitter { current: Some(-1.0), ..m }),
        of(Emitter { temperature: 0.0, ..m }),
        of(Emitter { temperature: 1e5, ..m }),
        of(Emitter { per_step: 0, ..m }),
        of(Emitter { particle: Particle { charge: 0.0, ..ELECTRON }, ..m }),
        of(Emitter { particle: Particle { mass: -1.0, ..ELECTRON }, ..m }),
        // Far too dense for its steps.
        GapInput { voltage: None, ..of(Emitter { current: Some(1e9), temperature: 1.0, ..m }) },
    ] {
        let e = solve_plasma_gap(&i).unwrap_err();
        assert!(!matches!(e, Error::Internal(_)), "{i:?}: {e}");
    }
}
