//! Strong beams of sound ([`fieldcraft_solver::sound_beam`]) against the closed forms of their equation.
//!
//! - **A focused disc**, on its axis: |p| = 2p₀/|1 − z/F| |sin(k a²/(4z) (1 − z/F))|, and across its focus
//!   2J₁(kar/F)/(kar/F) (B. G. Lucas, T. G. Muir, *The field of a focusing source*, J. Acoust. Soc. Am.
//!   72:1289–1296, 1982).
//! - **A Gaussian beam**, with ζ = 2z/(ka²): p₁ = p₀/√(1 + ζ²) on the axis. Its weak second harmonic goes
//!   with the beam's own square, p₁² = p₀²(1 − iζ)⁻² e^{…}, which spreads at 2k as a Gaussian of the
//!   same ka²/2: |p₂| = βωp₀²/(2ρc³) (ka²/2) |ln(1 − iζ)|/√(1 + ζ²).

use fieldcraft_solver::sound_beam::{BeamInput, BeamLayer, BeamSource, MAX_HARMONICS, MAX_LAYERS, solve_sound_beam};
use fieldcraft_solver::{BeamResult, Error};

const PI: f64 = std::f64::consts::PI;
const WATER: BeamLayer = BeamLayer { thickness: None, density: 1000.0, sound_speed: 1500.0, b_over_a: 5.0, absorption: 0.0, absorption_power: 2.0 };
const BOWL: BeamSource = BeamSource { frequency: 1e6, pressure: 2e5, radius: 0.015, focal_length: Some(0.06), gaussian: false };

fn through(source: BeamSource, layers: Vec<BeamLayer>, depth: f64, harmonics: usize) -> BeamInput {
    BeamInput { source, layers, depth, harmonics, stations: 100, width: None, radial_points: None, steps: None }
}

fn solve(input: &BeamInput) -> BeamResult {
    solve_sound_beam(input).unwrap()
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

#[test]
fn a_focused_disc_has_its_linear_field() {
    let r = solve(&through(BOWL, vec![WATER], 0.09, 1));
    let (k, f) = (2.0 * PI * BOWL.frequency / WATER.sound_speed, 0.06);
    let turn = |z: f64| k * BOWL.radius.powi(2) / (4.0 * z);
    let exact = |z: f64| {
        let short = 1.0 - z / f;
        if short.abs() < 1e-9 { 2.0 * BOWL.pressure * turn(z) } else { 2.0 * BOWL.pressure / short.abs() * (turn(z) * short).sin().abs() }
    };
    let gain = 2.0 * turn(f);
    close(r.gain, gain, 1e-12);
    for s in r.stations.iter().filter(|s| s.depth > 0.5 * f) {
        assert!((s.harmonics[0] - exact(s.depth)).abs() < 0.01 * gain * BOWL.pressure, "{}: {} vs {}", s.depth, s.harmonics[0], exact(s.depth));
        // One harmonic is a sine.
        close(s.wave.compression, -s.wave.rarefaction, 1e-9);
        close(s.wave.intensity, s.harmonics[0].powi(2) / (2.0 * 1.5e6), 1e-9);
    }
    // The highest pressure is a little before the focus.
    let best = (0..4000).map(|i| 0.03 + 1e-5 * i as f64).fold((0.0, 0.0), |b, z| if exact(z) > b.1 { (z, exact(z)) } else { b });
    close(r.compression[0], best.0, 0.02);
    close(r.compression[1], best.1, 0.005);
    // Half of 2J₁(v)/v is at v = 2.2151; the beam is somewhat narrower where the pressure is highest.
    close(r.focus_width.unwrap(), 2.0 * 2.2151 * r.compression[0] / (k * BOWL.radius), 0.1);
    assert!(r.focus_length.unwrap() > 4.0 * r.focus_width.unwrap());
    assert!(r.across[0].0 == 0.0 && r.across.len() > 20 && r.across.windows(2).all(|w| w[1].0 > w[0].0));
    // Nothing takes from it on its way, but the fading of the sound that leaves the grid.
    close(r.source_power, PI * BOWL.radius.powi(2) * BOWL.pressure.powi(2) / (2.0 * 1.5e6), 1e-9);
    assert!(r.stations.iter().all(|s| s.power < r.source_power * (1.0 + 1e-9) && s.power > 0.9 * r.source_power));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
}

/// Far past its focus the beam opens as it closed, and the grid with it: nothing takes from its power but the sharp rim of the
/// source, which the steps damp. A grid too narrow for it says what it lost.
#[test]
fn a_beam_keeps_its_power_past_its_focus() {
    let long = BeamInput { stations: 5, radial_points: Some(80), steps: Some(600), ..through(BOWL, vec![WATER], 0.5, 1) };
    let r = solve(&long);
    assert!(r.stations.iter().all(|s| s.power > 0.97 * r.source_power && s.power < r.source_power * (1.0 + 1e-9)), "{:?}", r.stations);
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    let narrow = solve(&BeamInput { width: Some(0.12), ..long });
    assert!(narrow.stations.last().unwrap().power < 0.85 * r.source_power);
    assert!(narrow.warnings.iter().any(|w| w.contains("rim of the grid")), "{:?}", narrow.warnings);
}

/// A source so wide and strong that the squares of its pressure over its area pass the largest number, in a fluid so dense
/// that its power does not.
#[test]
fn a_power_within_the_numbers_is_reported() {
    let source = BeamSource { frequency: 1e6, pressure: 1e150, radius: 1e5, focal_length: None, gaussian: false };
    let input = BeamInput { radial_points: Some(80), steps: Some(20), ..through(source, vec![BeamLayer { density: 1e200, ..WATER }], 1e8, 1) };
    let r = solve(&input);
    close(r.source_power, PI * 1e10 * (1e300 / (2.0 * 1.5e203)), 1e-9);
    assert!(r.stations.iter().all(|s| s.power > 0.9 * r.source_power && s.power.is_finite()), "{:?}", r.stations.last());
}

const GAUSSIAN: BeamSource = BeamSource { frequency: 1e6, pressure: 1e4, radius: 0.01, focal_length: None, gaussian: true };

#[test]
fn a_gaussian_beam_makes_its_second_harmonic() {
    let r = solve(&through(GAUSSIAN, vec![WATER], 0.4, 3));
    let omega = 2.0 * PI * GAUSSIAN.frequency;
    let rayleigh = omega / 1500.0 * GAUSSIAN.radius.powi(2) / 2.0;
    let beta = 3.5;
    let made = beta * omega * GAUSSIAN.pressure.powi(2) / (2.0 * 1000.0 * 1500f64.powi(3)) * rayleigh;
    for s in r.stations.iter().filter(|s| s.depth > 0.05) {
        let zeta = s.depth / rayleigh;
        let spread = (1.0 + zeta * zeta).sqrt();
        close(s.harmonics[0], GAUSSIAN.pressure / spread, 1e-3);
        close(s.harmonics[1], made * spread.ln().hypot(zeta.atan()) / spread, 3e-3);
    }
}

/// Twice the density behind an interface lets 4/3 of the pressure and 8/9 of the power through, and its
/// absorption takes them from there on.
#[test]
fn a_layer_passes_and_absorbs() {
    // At 0.1 m one of the depths listed is the interface itself.
    for end in [0.099, 0.1] {
        let first = BeamLayer { thickness: Some(end), ..WATER };
        let second = BeamLayer { density: 2000.0, absorption: 5.0, ..WATER };
        let r = solve(&through(GAUSSIAN, vec![first, second], 0.2, 1));
        let rayleigh = PI * GAUSSIAN.radius.powi(2) / 1.5e-3;
        let whole = PI * GAUSSIAN.radius.powi(2) * GAUSSIAN.pressure.powi(2) / (4.0 * 1.5e6);
        close(r.source_power, whole, 1e-3);
        for s in &r.stations {
            let beam = GAUSSIAN.pressure / (1.0 + (s.depth / rayleigh).powi(2)).sqrt();
            let inside = s.depth - end;
            if inside < -1e-12 {
                close(s.harmonics[0], beam, 1e-3);
                assert_eq!(s.wave.heating, 0.0);
            } else {
                let kept = (-5.0 * inside).exp();
                close(s.harmonics[0], beam * 4.0 / 3.0 * kept, 1e-3);
                close(s.power, whole * 8.0 / 9.0 * kept * kept, 2e-3);
                close(s.wave.heating, 10.0 * s.wave.intensity, 1e-9);
            }
        }
        // Nothing heats the first layer, and the sound only weakens in the second: the most is right behind the interface.
        assert!((r.heating[0] - end).abs() < 1e-12, "{:?}", r.heating);
        let passed = 4.0 / 3.0 * GAUSSIAN.pressure / (1.0 + (end / rayleigh).powi(2)).sqrt();
        close(r.heating[1], 10.0 * passed * passed / (2.0 * 2000.0 * 1500.0), 2e-3);
    }
}

/// Strong sound is higher in its compression than it is low in its rarefaction, and heats more than its
/// first harmonic would.
#[test]
fn a_strong_focused_beam_steepens() {
    let thick = BeamLayer { absorption: 5.0, ..WATER };
    let loud = BeamSource { pressure: 4e5, ..BOWL };
    let coarse = BeamInput { radial_points: Some(150), steps: Some(200), ..through(loud, vec![thick], 0.08, 8) };
    let r = solve(&coarse);
    assert!(r.compression[1] > -1.15 * r.rarefaction[1] && r.rarefaction[1] < 0.0, "{:?} {:?}", r.compression, r.rarefaction);
    let sine = solve(&BeamInput { harmonics: 1, ..coarse.clone() });
    assert!(r.heating[1] > 1.05 * sine.heating[1], "{:?} {:?}", r.heating, sine.heating);
    let peak = r.waveform.iter().copied().fold(0.0, f64::max);
    close(peak, r.compression[1], 1e-9);
    // Two harmonics cannot follow it, and say so.
    let few = solve(&BeamInput { harmonics: 2, ..coarse });
    assert!(few.warnings.iter().any(|w| w.contains("harmonics")), "{:?}", few.warnings);
}

#[test]
fn what_is_no_beam_is_refused_or_warned_of() {
    let good = through(BOWL, vec![WATER], 0.01, 1);
    let layer = |l: BeamLayer| BeamInput { layers: vec![l], ..good.clone() };
    let source = |s: BeamSource| BeamInput { source: s, ..good.clone() };
    for bad in [
        source(BeamSource { frequency: 0.0, ..BOWL }),
        source(BeamSource { pressure: f64::NAN, ..BOWL }),
        source(BeamSource { radius: -1.0, ..BOWL }),
        source(BeamSource { focal_length: Some(0.0), ..BOWL }),
        layer(BeamLayer { density: 0.0, ..WATER }),
        layer(BeamLayer { sound_speed: f64::INFINITY, ..WATER }),
        layer(BeamLayer { b_over_a: -1.0, ..WATER }),
        layer(BeamLayer { absorption: f64::NAN, ..WATER }),
        layer(BeamLayer { absorption_power: 9.0, ..WATER }),
        layer(BeamLayer { thickness: Some(0.005), ..WATER }),
        BeamInput { layers: vec![WATER; 2], ..good.clone() },
        BeamInput { layers: Vec::new(), ..good.clone() },
        BeamInput { layers: vec![BeamLayer { thickness: Some(1.0), ..WATER }; MAX_LAYERS + 1], ..good.clone() },
        BeamInput { depth: f64::INFINITY, ..good.clone() },
        BeamInput { harmonics: 0, ..good.clone() },
        BeamInput { harmonics: MAX_HARMONICS + 1, ..good.clone() },
        BeamInput { stations: 0, ..good.clone() },
        BeamInput { width: Some(0.01), ..good.clone() },
        BeamInput { radial_points: Some(1), ..good.clone() },
        BeamInput { steps: Some(0), ..good.clone() },
    ] {
        assert!(matches!(solve_sound_beam(&bad), Err(Error::Invalid(_))), "{bad:?}");
    }
    for bad in [
        BeamInput { radial_points: Some(usize::MAX), ..good.clone() },
        BeamInput { steps: Some(usize::MAX), ..good.clone() },
        source(BeamSource { frequency: 1e30, ..BOWL }),
        // One step is asked for, and every station takes one of its own.
        BeamInput { radial_points: Some(10_000), width: Some(4.0 * BOWL.radius), harmonics: 256, steps: Some(1), stations: 2000, ..good.clone() },
    ] {
        assert!(matches!(solve_sound_beam(&bad), Err(Error::Limit(_))), "{bad:?}");
    }
    // Heat past the largest number.
    let hot = solve_sound_beam(&BeamInput { source: GAUSSIAN, ..layer(BeamLayer { absorption: 1e308, ..WATER }) });
    assert!(matches!(hot, Err(Error::Invalid(_))), "{hot:?}");
    let wave = solve_sound_beam(&BeamInput { harmonics: 8, ..source(BeamSource { pressure: 1e15, ..BOWL }) });
    assert!(matches!(wave, Err(Error::NotConverged(_))), "{wave:?}");
    // One harmonic alone does not steepen.
    solve(&BeamInput { radial_points: Some(80), steps: Some(1), ..source(BeamSource { pressure: 1e15, ..BOWL }) });
    // A wide aperture, a small source, and a peak right at it.
    let warned = |s: BeamSource, says: &str| {
        let r = solve(&BeamInput { radial_points: Some(20), steps: Some(20), ..source(s) });
        assert!(r.warnings.iter().any(|w| w.contains(says)), "{says}: {:?}", r.warnings);
    };
    warned(BeamSource { focal_length: Some(0.03), ..BOWL }, "aperture");
    warned(BeamSource { radius: 0.001, ..BOWL }, "too small");
    warned(BOWL, "nearer than");
}
