//! Waves in a section against closed forms: a force in an endless solid, a plane wave at a liquid's bed, the speed of Rayleigh's
//! wave and the balance of the energy.

use std::f64::consts::PI;

use fieldcraft_solver::ultrasound::{BOTTOM, LEFT, Medium, Region, Shape, Side, Source, TOP, WaveInput, solve_ultrasound};

const ALUMINIUM: Medium = Medium { density: 2700.0, longitudinal: 6300.0, shear: 3100.0 };
const WATER: Medium = Medium { density: 1000.0, longitudinal: 1480.0, shear: 0.0 };

fn input(size: [f64; 2], sides: [Side; 4], source: Source) -> WaveInput {
    WaveInput {
        size,
        medium: ALUMINIUM,
        regions: Vec::new(),
        sides,
        source,
        frequency: 1e6,
        cycles: 3.0,
        duration: 1e-5,
        sensors: Vec::new(),
        resolution: 20,
        readings: 20_000,
        picture: 0,
    }
}

fn burst(frequency: f64, t: f64) -> f64 {
    if t > 0.0 && t < 3.0 / frequency { 0.5 * (1.0 - (2.0 * PI * frequency * t / 3.0).cos()) * (2.0 * PI * frequency * t).sin() } else { 0.0 }
}

/// The source's work stays in a body with free sides and planes of symmetry, whatever is in it, to round-off; and the
/// result does not depend on the number of threads.
#[test]
fn a_closed_section_keeps_the_energy() {
    let source = Source::Pressure { side: TOP, from: 0.002, to: 0.0095, amplitude: 1e5 };
    for sides in [[Side::Free; 4], [Side::Symmetry, Side::Free, Side::Symmetry, Side::Free]] {
        let mut section = input([0.02, 0.01], sides, source);
        section.regions = vec![
            Region { shape: Shape::Rectangle { corner: [0.0, 0.0], size: [0.004, 0.01] }, medium: Some(WATER) },
            Region { shape: Shape::Ellipse { centre: [0.012, 0.005], radii: [0.003, 0.001], angle: 0.5 }, medium: None },
        ];
        section.sensors = vec![[0.002, 0.005], [0.018, 0.01]];
        section.picture = 40;
        let r = fieldcraft_parallel::with_threads(1, || solve_ultrasound(&section)).unwrap();
        eprintln!("{} steps of {:?} cells, {} J/m, off by {:.1e}", r.steps, r.cells, r.work, r.energy / r.work - 1.0);
        assert!(r.work > 0.0 && (r.energy / r.work - 1.0).abs() < 1e-11);
        assert!(r.sensors[0].pressure.is_some() && r.sensors[1].pressure.is_none());
        let picture = r.picture.as_ref().unwrap();
        assert_eq!((picture.speed.len(), picture.speed[0].len()), (40, 40));
        // The hole's middle, and a point beside it.
        assert!(picture.speed[20][24] == 0.0 && picture.speed[20][35] > 0.0);
        assert_eq!(fieldcraft_parallel::with_threads(4, || solve_ultrasound(&section)).unwrap(), r);
    }
}

/// The velocity `r` from a line force of 1 N/m, along it or across it, in an endless solid. With g = H(t − r/c)/2π√(t² − r²/c²) of the
/// two waves the displacement is **u** = (g_β/β² − ∇∇·∬(g_β − g_α))**f**/ρ (G. Eason, J. Fulton, I. N. Sneddon, Phil. Trans. R.
/// Soc. A 248:575–607, 1956), whose derivatives are closed forms; it is convolved with the force's rate.
fn line_force(time: f64, r: f64, along: bool) -> f64 {
    let Medium { density, longitudinal: a, shear: b } = ALUMINIUM;
    let rate = |t: f64| (burst(1e6, t + 1e-10) - burst(1e6, t - 1e-10)) / 2e-10;
    // Of a part of the solution by R = √(t² − s²), with t = s + q² to take out the root's end.
    let sum = |c: f64, part: &dyn Fn(f64) -> f64| {
        let s = r / c;
        if time <= s {
            return 0.0;
        }
        let (n, most) = (2000, (time - s).sqrt());
        (0..n)
            .map(|i| {
                let q = (i as f64 + 0.5) / n as f64 * most;
                part(q * (q * q + 2.0 * s).sqrt()) * rate(time - s - q * q) * 2.0 * q * most / n as f64
            })
            .sum::<f64>()
    };
    let near = |root: f64| root / (r * r);
    let (fast, slow) = if along { (a, b) } else { (b, a) };
    (sum(fast, &|root| 1.0 / (fast * fast * root) + near(root)) - sum(slow, &near)) / (2.0 * PI * density)
}

/// In a section whose four sides are absorbing.
#[test]
fn a_force_in_an_endless_solid() {
    let source = Source::Force { at: [0.01, 0.01], force: [1.0, 0.0] };
    let section = WaveInput { sensors: vec![[0.016, 0.01], [0.01, 0.016]], duration: 1.2e-5, ..input([0.02, 0.02], [Side::Absorbing; 4], source) };
    let r = solve_ultrasound(&section).unwrap();
    for (k, bound) in [(0, 0.025), (1, 0.09)] {
        let (mut off, mut all, mut most, mut late) = (0.0, 0.0, 0.0f64, 0.0f64);
        for (t, v) in r.time.iter().zip(&r.sensors[k].velocity).step_by(5) {
            let want = line_force(*t, 0.006, k == 0);
            off += (v[0] - want).powi(2);
            all += want * want;
            most = most.max(want.abs());
            if *t > 8e-6 {
                late = late.max((v[0] - want).abs());
            }
            assert!(v[1].abs() < 1e-3 * 4e-6, "across the force by symmetry: {}", v[1]);
        }
        eprintln!("sensor {k}: off by {:.2e}, and {:.1e} of the peak once the waves are gone", (off / all).sqrt(), late / most);
        assert!((off / all).sqrt() < bound && late < 2e-3 * most);
    }
    assert!(r.energy < 1e-6 * r.work, "the layers take the waves in: {} of {}", r.energy, r.work);
    assert!(r.slowing > 1e-3 && r.slowing < 5e-3, "{}", r.slowing);
}

/// A plane wave straight at the bed of a liquid: with the impedances Z = ρc the reflected pressure is
/// (Z₂ − Z₁)/(Z₂ + Z₁) times that sent, and the transmitted one 2Z₂/(Z₂ + Z₁) times (L. M. Brekhovskikh, *Waves in Layered
/// Media*, 2nd ed., Academic Press 1980, §1).
#[test]
fn a_plane_wave_at_the_bed_of_a_liquid() {
    let source = Source::Pressure { side: TOP, from: 0.0, to: 2e-4, amplitude: 1.0 };
    let sides = [Side::Symmetry, Side::Symmetry, Side::Absorbing, Side::Free];
    let mut section = input([2e-4, 0.02], sides, source);
    section.regions = vec![Region { shape: Shape::Rectangle { corner: [-1.0, 0.01], size: [2.0, 1.0] }, medium: Some(WATER) }];
    (section.frequency, section.duration, section.resolution) = (5e5, 1.6e-5, 60);
    section.sensors = vec![[1e-4, 0.015], [1e-4, 0.005]];
    let r = solve_ultrasound(&section).unwrap();
    let (z1, z2) = (1000.0 * 1480.0, 2700.0 * 6300.0);
    let back = (z2 - z1) / (z2 + z1);
    let s = |t: f64| burst(5e5, t);
    let mut off = [0.0f64; 3];
    for (i, t) in r.time.iter().enumerate() {
        let (sent, returned) = (s(t - 0.005 / 1480.0), back * s(t - 0.015 / 1480.0));
        let through = 2.0 / (z1 + z2) * s(t - 0.01 / 1480.0 - 0.005 / 6300.0);
        let water = &r.sensors[0];
        off[0] = off[0].max((water.pressure.as_ref().unwrap()[i] - sent - returned).abs());
        off[1] = off[1].max((water.velocity[i][1] * z1 + sent - returned).abs());
        off[2] = off[2].max((r.sensors[1].velocity[i][1] + through).abs() * (z1 + z2) / 2.0);
    }
    eprintln!("{off:.4?} of the peaks");
    assert!(off.iter().all(|e| *e < 0.025), "{off:?}");
    // What went into the solid is gone, so the share that came back is left.
    assert!((r.energy / r.work - back * back).abs() < 2e-3, "{}", r.energy / r.work);
}

/// Rayleigh's wave along a free face goes at the root of (2 − c²/β²)² = 4√(1 − c²/α²)√(1 − c²/β²), here 2894.05 m/s.
/// The grid slows it by the square of its cells.
#[test]
fn a_surface_wave_goes_at_rayleighs_speed() {
    let source = Source::Pressure { side: TOP, from: 0.0097, to: 0.0103, amplitude: 1.0 };
    let sides = [Side::Absorbing, Side::Absorbing, Side::Absorbing, Side::Free];
    let mut section = input([0.04, 0.008], sides, source);
    (section.duration, section.sensors) = (1.4e-5, vec![[0.02, 0.008], [0.03, 0.008]]);
    let mut speed = |resolution: usize| {
        section.resolution = resolution;
        let r = solve_ultrasound(&section).unwrap();
        let [a, b] = [0, 1].map(|k| r.sensors[k].velocity.iter().map(|v| v[1]).collect::<Vec<_>>());
        // The delay at which the two are most alike.
        let alike = |lag: usize| a.iter().zip(&b[lag..]).map(|(a, b)| a * b).sum::<f64>();
        let best = (1..b.len() - 1).max_by(|i, j| alike(*i).total_cmp(&alike(*j))).unwrap();
        let [before, at, after] = [best - 1, best, best + 1].map(alike);
        let delay = (best as f64 + 0.5 * (before - after) / (before - 2.0 * at + after)) * r.step;
        // It keeps its height along the face.
        assert!((r.sensors[1].peak[0] / r.sensors[0].peak[0] - 1.0).abs() < 0.12, "{:?} {:?}", r.sensors[0].peak, r.sensors[1].peak);
        0.01 / delay
    };
    let (coarse, fine) = (speed(20), speed(40));
    eprintln!("{coarse} and {fine} m/s at 20 and 40 cells in a wavelength");
    assert!((coarse / 2894.05 - 1.0).abs() < 1e-2 && (fine / 2894.05 - 1.0).abs() < 3e-3, "{coarse} {fine}");
    let limit = fine + (fine - coarse) / 3.0;
    assert!((limit / 2894.05 - 1.0).abs() < 5e-4, "{limit}");
}

#[test]
fn what_makes_no_sense_is_refused() {
    let top = Source::Pressure { side: TOP, from: 0.0, to: 0.01, amplitude: 1.0 };
    let good = WaveInput { duration: 1e-7, sensors: vec![[0.005, 0.005]], ..input([0.01, 0.01], [Side::Free; 4], top) };
    solve_ultrasound(&good).unwrap();
    let hole = |x: f64| Region { shape: Shape::Rectangle { corner: [x, x], size: [0.02, 0.02] }, medium: None };
    let force = |x: f64, f: [f64; 2]| Source::Force { at: [x, 0.005], force: f };
    let cases: [(&dyn Fn(&mut WaveInput), &str); 22] = [
        (&|i| i.size[0] = 0.0, "size"),
        (&|i| i.size[1] = 1e9, "cells"),
        (&|i| i.medium.density = f64::NAN, "density"),
        (&|i| i.medium.longitudinal = 0.0, "speed"),
        (&|i| i.medium.shear = 7000.0, "shear"),
        (&|i| i.frequency = 0.0, "frequency"),
        (&|i| i.frequency = 1e300, "cells"),
        (&|i| i.duration = f64::INFINITY, "duration"),
        (&|i| i.duration = 1e6, "steps"),
        (&|i| i.cycles = 0.0, "cycles"),
        (&|i| i.resolution = 1, "wavelength"),
        (&|i| i.readings = 0, "readings"),
        (&|i| i.sensors = vec![[0.02, 0.0]], "sensors"),
        (&|i| i.regions = vec![hole(0.002)], "sensor"),
        (&|i| i.regions = vec![hole(-0.001)], "nothing"),
        (&|i| i.regions = vec![Region { shape: Shape::Ellipse { centre: [0.0; 2], radii: [0.0, 1.0], angle: 0.0 }, medium: None }], "region"),
        (&|i| i.sides[TOP] = Side::Absorbing, "free side"),
        (&|i| i.source = Source::Pressure { side: BOTTOM, from: 0.005, to: 0.02, amplitude: 1.0 }, "on its side"),
        (&|i| i.source = Source::Pressure { side: LEFT, from: 0.0, to: 0.01, amplitude: 0.0 }, "pressure"),
        (&|i| i.source = force(0.02, [1.0, 0.0]), "in the section"),
        (&|i| i.source = force(0.005, [0.0, 0.0]), "force"),
        (&|i| (i.regions, i.source) = (vec![hole(0.002)], force(0.005, [1.0, 0.0])), "hole"),
    ];
    for (change, says) in cases {
        let mut bad = good.clone();
        change(&mut bad);
        let e = solve_ultrasound(&bad).unwrap_err().to_string();
        assert!(e.contains(says), "{says}: {e}");
    }
}
