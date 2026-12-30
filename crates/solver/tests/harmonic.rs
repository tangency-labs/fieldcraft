//! Direct steady-state harmonic response (#881) against closed-form solutions. Run with
//! `--nocapture` to see the errors.
//!
//! - A grounded oscillator (spring k, dashpot c, mass m, force F along X):
//!   U = F / (k − mω² + icω), so |U| = F/√((k − mω²)² + (cω)²) and U lags F by
//!   atan2(cω, k − mω²); with structural damping alone, |U(ωₙ)| = F/(kη) and U lags by π/2.
//!   Two forces a quarter turn apart add as complex numbers.
//! - A clamped–free bar under an axial end force F cos ωt (Graff, *Wave Motion in Elastic
//!   Solids*, Dover 1991, §2.2): u(L) = F tan(κL)/(EAκ), κ = ω√(ρ/E); the response at ω → 0 is
//!   the static one; its first resonance is the frequency step's first mode, at c/(4L).
//! - The same bar with Rayleigh damping (an axial cantilever): at its first natural frequency the
//!   mode's term of the modal sum is φ(L)² F/(i 2ζ₁ω₁²), Q = 1/(2ζ₁) times its static share
//!   φ(L)² F/ω₁² (Craig & Kurdila, *Fundamentals of Structural Dynamics*, 2nd ed., 2006, §3.4,
//!   §10.4), and the response peaks there.
//! - The result is the same bit for bit on one thread and on several; caps, cancellation and what
//!   the solver cannot do are errors that say so.

mod common;

use std::f64::consts::PI;

use common::{grid, incompatible, iso};
use fieldcraft_model::*;
use fieldcraft_solver::{Error, FrequencyOptions, HarmonicOptions, HarmonicResult, Limits, MassKind, solve_frequency, solve_harmonic, solve_static};

/// A grounded oscillator on node 1: a spring `k` and (when `c` > 0) a dashpot `c` to the ground
/// along X, a point mass `m`, the other directions held, and a harmonic step `Shake` loaded by
/// `forces` (name, force along X, phase in radians).
fn oscillator(k: f64, m: f64, c: f64, harmonic: Harmonic, forces: &[(&str, f64, f64)]) -> Model {
    let mut model = Model::default();
    model.set_node(1, [0.0; 3]).unwrap();
    model.add_set("n", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let n = Target::Set("n".into());
    model.add_spring("k", Spring::Spring { first: n.clone(), second: None, direction: Direction::Dof(1), stiffness: k }).unwrap();
    if c > 0.0 {
        model.add_spring("c", Spring::Dashpot { first: n.clone(), second: None, direction: Direction::Dof(1), coefficient: c }).unwrap();
    }
    model.add_mass("m", PointMass { target: n.clone(), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
    model
        .add_boundary_condition("yz", BoundaryCondition::Displacement { target: n.clone(), values: [None, Some(0.0), Some(0.0), None, None, None] })
        .unwrap();
    let phases = forces.iter().filter(|f| f.2 != 0.0).map(|(name, _, phase)| LoadPhase { load: name.to_string(), phase: *phase }).collect();
    let mut step = Step::new("Shake", Procedure::Harmonic(Harmonic { phases, ..harmonic }));
    step.boundary_conditions.insert("yz".into());
    for (name, f, _) in forces {
        model.add_load(name, Load::Force { target: n.clone(), vector: [*f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        step.loads.insert(name.to_string());
    }
    model.add_step(step, None).unwrap();
    model
}

fn solve(model: &Model, step: &str) -> HarmonicResult {
    solve_harmonic(model, Some(step), &HarmonicOptions { mass: MassKind::Consistent }, &Limits::default()).unwrap()
}

/// U = X + iY of node 1 along X at every frequency.
fn response(r: &HarmonicResult, node: usize, dof: usize) -> Vec<(f64, f64, f64)> {
    r.frames.iter().map(|f| (f.frequency, f.displacement[node][dof], f.displacement_imag[node][dof])).collect()
}

/// k = 400 N/m, m = 2.5 kg, c = 3 N·s/m (ωₙ = √160 = 12.649 rad/s, fₙ = 2.0132 Hz, ζ = 0.0474),
/// F = 8 N, at nine frequencies from 0.5 to 8 Hz in a constant ratio (through resonance):
/// |U| = F/√((k − mω²)² + (cω)²) and its phase −atan2(cω, k − mω²), to 1e-10.
#[test]
fn grounded_oscillator_amplitude_and_phase() {
    let (k, m, c, force) = (400.0, 2.5, 3.0, 8.0);
    let sweep = Harmonic { spacing: Spacing::Log, ..Harmonic::new(0.5, 8.0, 9) };
    let model = oscillator(k, m, c, sweep.clone(), &[("F", force, 0.0)]);
    let r = solve(&model, "Shake");
    assert_eq!(r.frequencies(), sweep.frequencies());
    assert_eq!((r.nodes.as_slice(), r.stats.equations), (&[1u32][..], 1));
    for (f, x, y) in response(&r, 0, 0) {
        let w = 2.0 * PI * f;
        let (re, im) = (k - m * w * w, c * w);
        let amplitude = force / (re * re + im * im).sqrt();
        let phase = -im.atan2(re);
        let (got_amplitude, got_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
        eprintln!("oscillator at {f:.4} Hz: |U| {got_amplitude:.12e} vs {amplitude:.12e}, phase {got_phase:.12} vs {phase:.12}");
        assert!((got_amplitude - amplitude).abs() <= 1e-10 * amplitude, "{f} Hz");
        assert!((got_phase - phase).abs() <= 1e-10, "{f} Hz");
    }
    // Below resonance the response follows the force, above it opposes it.
    let first = r.frames.first().unwrap().displacement[0][0];
    let last = r.frames.last().unwrap().displacement[0][0];
    assert!(first > 0.0 && last < 0.0, "{first} {last}");
    assert!(r.frames.iter().all(|f| f.displacement[0][1] == 0.0 && f.displacement_imag[0][2] == 0.0), "Y and Z are held");
}

/// Structural damping alone (η = 0.05, no dashpot) at the natural frequency √(k/m)/2π: the
/// spring's k − mω² cancels to round-off, so |U| = F/(kη) = 8/(400 · 0.05) = 0.4 m, lagging the
/// force by a quarter turn.
#[test]
fn structural_damping_bounds_the_resonance() {
    let (k, m, force, eta) = (400.0_f64, 2.5_f64, 8.0_f64, 0.05_f64);
    let natural = (k / m).sqrt() / (2.0 * PI);
    let harmonic = Harmonic { damping: Damping { structural: eta, ..Damping::default() }, ..Harmonic::new(natural, natural, 1) };
    let r = solve(&oscillator(k, m, 0.0, harmonic, &[("F", force, 0.0)]), "Shake");
    let (_, x, y) = response(&r, 0, 0)[0];
    let (amplitude, phase) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
    eprintln!("structural damping at resonance: |U| {amplitude:.15} vs F/(kη) 0.4, phase {phase:.15}");
    assert!((amplitude - force / (k * eta)).abs() <= 1e-12, "{amplitude}");
    assert!((phase + PI / 2.0).abs() <= 1e-12, "{phase}");
}

/// Two forces on the oscillator, 8 N at phase 0 and 6 N a quarter turn ahead (π/2): their sum is
/// 8 + 6i, so U = (8 + 6i)/(k − mω² + icω) at 1 Hz, real and imaginary parts to 1e-12 of |U|.
#[test]
fn phases_add_the_loads_as_complex_numbers() {
    let (k, m, c) = (400.0, 2.5, 3.0);
    let model = oscillator(k, m, c, Harmonic::new(1.0, 1.0, 1), &[("F1", 8.0, 0.0), ("F2", 6.0, PI / 2.0)]);
    let r = solve(&model, "Shake");
    let (_, x, y) = response(&r, 0, 0)[0];
    let w = 2.0 * PI;
    let (a, b) = (k - m * w * w, c * w);
    // (8 + 6i)(a − ib)/(a² + b²).
    let d = a * a + b * b;
    let (want_x, want_y) = ((8.0 * a + 6.0 * b) / d, (6.0 * a - 8.0 * b) / d);
    let size = (want_x * want_x + want_y * want_y).sqrt();
    eprintln!("phased loads: U = {x:.15e} + {y:.15e}i vs {want_x:.15e} + {want_y:.15e}i");
    assert!((x - want_x).abs() <= 1e-12 * size && (y - want_y).abs() <= 1e-12 * size);
    // Without the phase the two forces simply add: 14 N.
    let together = solve(&oscillator(k, m, c, Harmonic::new(1.0, 1.0, 1), &[("F1", 8.0, 0.0), ("F2", 6.0, 0.0)]), "Shake");
    let (_, x, y) = response(&together, 0, 0)[0];
    assert!((x - 14.0 * a / d).abs() <= 1e-12 * size && (y + 14.0 * b / d).abs() <= 1e-12 * size);
}

/// Length 2 m, E = 200 GPa, A = 1 cm², ρ = 7800 kg/m³ (c = √(E/ρ) = 5063.7 m/s): the first
/// fixed–free mode is at c/(4L) = 632.96 Hz.
const L: f64 = 2.0;
const E: f64 = 2.0e11;
const AREA: f64 = 1e-4;
const RHO: f64 = 7800.0;
const F: f64 = 1000.0;
/// Rod2 elements along the bar: h = 5 cm.
const ELEMENTS: u32 = 40;

/// The bar along X, node 1 clamped, every node held in Y and Z, the end force F along X; steps
/// `Pull` (static), `Modes` (frequency) and `Shake` (harmonic, `harmonic`).
fn bar(harmonic: Harmonic) -> Model {
    let mut m = Model::default();
    for i in 0..=ELEMENTS {
        m.set_node(i + 1, [L * f64::from(i) / f64::from(ELEMENTS), 0.0, 0.0]).unwrap();
    }
    for i in 1..=ELEMENTS {
        m.set_element(i, ElementKind::Rod2, vec![i, i + 1]).unwrap();
    }
    m.add_set("bar", Set { elements: (1..=ELEMENTS).collect(), ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("line", Set { nodes: (1..=ELEMENTS + 1).collect(), ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![ELEMENTS + 1], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: E, poisson: 0.3 }), density: Some(RHO), ..Material::default() })
        .unwrap();
    m.add_section(
        "bar",
        Section {
            set: "bar".into(),
            material: "Steel".into(),
            kind: SectionKind::Rod { area: AREA },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("root", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_boundary_condition(
        "line",
        BoundaryCondition::Displacement { target: Target::Set("line".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_load("pull", Load::Force { target: Target::Set("tip".into()), vector: [F, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    for (name, procedure, loaded) in [
        ("Pull", Procedure::Static {}, true),
        ("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }, false),
        ("Shake", Procedure::Harmonic(harmonic), true),
    ] {
        let mut step = Step::new(name, procedure);
        step.boundary_conditions = ["root".to_string(), "line".to_string()].into();
        if loaded {
            step.loads.insert("pull".into());
        }
        m.add_step(step, None).unwrap();
    }
    m
}

/// The tip's index in the result.
fn tip(r: &HarmonicResult) -> usize {
    r.nodes.binary_search(&(ELEMENTS + 1)).unwrap()
}

/// The bar's first natural frequency and its mass-normalised mode shape at the tip (along X).
fn first_mode(m: &Model) -> (f64, f64) {
    let modes = solve_frequency(m, Some("Modes"), &FrequencyOptions { mass: MassKind::Consistent, shift: None }, &Limits::default()).unwrap();
    let tip = modes.nodes.binary_search(&(ELEMENTS + 1)).unwrap();
    (modes.modes[0].frequency, modes.modes[0].shape[tip][0])
}

/// At κL = 1 (ω = c/L = 2531.8 rad/s, 402.95 Hz) the end moves by F L tan(1)/(EA) = 1.5574e-4 m.
/// Forty linear elements with consistent mass stiffen the bar's waves by (κh)²/24 = 2.6e-5 (κh =
/// 0.025), which moves u(L) by 1.2 times that (d ln u / d ln κ = κL/(sin κL cos κL) − 1 = 1.20 at
/// κL = 1): within 1e-3. Undamped, the response has no imaginary part, and the result warns
/// that it is unbounded near the natural frequencies.
#[test]
fn clamped_bar_follows_the_closed_form() {
    let c = (E / RHO).sqrt();
    let omega = c / L;
    let f = omega / (2.0 * PI);
    let r = solve(&bar(Harmonic::new(f, f, 1)), "Shake");
    let (_, x, y) = response(&r, tip(&r), 0)[0];
    let kappa = omega * (RHO / E).sqrt();
    let exact = F * (kappa * L).tan() / (E * AREA * kappa);
    let err = (x - exact).abs() / exact;
    eprintln!("clamped bar at κL = 1 ({f:.3} Hz): u(L) {x:.10e} vs F tan(κL)/(EAκ) {exact:.10e}, error {err:.1e}");
    assert!(err < 1e-3, "{err}");
    assert!(y.abs() <= 1e-12 * x.abs(), "{y}");
    assert!(r.warnings.iter().any(|w| w == fieldcraft_solver::harmonic::UNDAMPED), "{:?}", r.warnings);
}

/// At 1 mHz (ω²/ω₁² = 2.5e-12) the response is the static stretch F L/(EA) = 1e-4 m, to 1e-9.
#[test]
fn a_slow_harmonic_load_is_static() {
    let m = bar(Harmonic::new(1e-3, 1e-3, 1));
    let r = solve(&m, "Shake");
    let statics = solve_static(&m, Some("Pull"), &Limits::default()).unwrap();
    let at = statics.nodes.binary_search(&(ELEMENTS + 1)).unwrap();
    let (_, x, _) = response(&r, tip(&r), 0)[0];
    let u = statics.displacement[at][0];
    eprintln!("slow harmonic load: u(L) {x:.15e} vs static {u:.15e} and F L/(EA) {:.15e}", F * L / (E * AREA));
    assert!((x - u).abs() <= 1e-9 * u);
    assert!((u - F * L / (E * AREA)).abs() <= 1e-9 * u);
}

/// The first resonance is the frequency step's first mode, within 1e-3 of c/(4L) = 632.96 Hz.
/// With structural damping η = 0.02 a sweep from 0.9 f₁ to 1.1 f₁ in 21 even steps peaks at
/// f₁ (point 10), and the tip's in-phase response changes sign through it: it follows the force
/// below (point 9) and opposes it above (point 11).
#[test]
fn the_bar_resonates_at_its_first_natural_frequency() {
    let m = bar(Harmonic::new(1.0, 1.0, 1));
    let (f1, _) = first_mode(&m);
    let quarter = (E / RHO).sqrt() / (4.0 * L);
    eprintln!("bar's first mode {f1:.6} Hz vs c/(4L) {quarter:.6} Hz");
    assert!((f1 - quarter).abs() < 1e-3 * quarter);
    let damped = Harmonic { damping: Damping { structural: 0.02, ..Damping::default() }, ..Harmonic::new(0.9 * f1, 1.1 * f1, 21) };
    let r = solve(&bar(damped), "Shake");
    let response = response(&r, tip(&r), 0);
    let size: Vec<f64> = response.iter().map(|(_, x, y)| (x * x + y * y).sqrt()).collect();
    let peak = (0..size.len()).max_by(|a, b| size[*a].total_cmp(&size[*b])).unwrap();
    eprintln!("damped sweep: peak at point {peak} ({:.4} Hz), |U| {:.4e}", response[peak].0, size[peak]);
    assert_eq!(peak, 10);
    assert!(!r.warnings.iter().any(|w| w.starts_with("undamped")), "damped: {:?}", r.warnings);
    // Every solve is refined to round-off: no warning of the backward error.
    assert!(!r.warnings.iter().any(|w| w.contains("backward error")), "refined: {:?}", r.warnings);
    assert!(response[9].1 > 0.0 && response[11].1 < 0.0, "{:?} {:?}", response[9], response[11]);
}

/// A sweep whose points are further apart than the bar's resonances are wide (their half-power width
/// is η f) reports a largest response far below the real one, and says so: it names the resonance
/// it steps over, where the frequency step and c/(4L) have it, and how much higher the response is
/// there. A fine sweep, and one across the antiresonances between two modes, say nothing.
#[test]
fn a_sweep_that_steps_over_a_resonance_names_it() {
    let (f1, _) = first_mode(&bar(Harmonic::new(1.0, 1.0, 1)));
    let damping = Damping { structural: 0.01, ..Damping::default() };
    let sweep = |from: f64, to: f64, points, damping| solve(&bar(Harmonic { damping, ..Harmonic::new(from * f1, to * f1, points) }), "Shake");
    let largest = |r: &HarmonicResult| response(r, tip(r), 0).iter().map(|(_, x, y)| (x * x + y * y).sqrt()).fold(0.0, f64::max);
    let warned = |r: &HarmonicResult| r.warnings.iter().find(|w| w.contains("steps over a resonance")).cloned();
    let numbers = |w: &str| -> Vec<f64> { w.split([' ', '(']).filter_map(|t| t.parse().ok()).collect() };
    let fine = sweep(0.95, 1.05, 201, damping);
    assert_eq!(warned(&fine), None);
    for points in [8, 14, 30] {
        let coarse = sweep(0.2, 1.8, points, damping);
        let w = warned(&coarse).unwrap_or_else(|| panic!("{points} points: {:?}", coarse.warnings));
        let [near, factor, ..] = numbers(&w)[..] else { panic!("{w}") };
        let missed = largest(&fine) / largest(&coarse);
        eprintln!("{points} points: near {near} Hz against {f1:.4}, {factor} times named, {missed:.2} missed");
        assert!((near - f1).abs() < 1e-2 * f1, "{near} against {f1}");
        assert!((factor - missed).abs() < 0.05 * missed + 0.05, "{factor} against {missed}");
    }
    // Between the first two modes, f₁ and 3 f₁, lies an antiresonance, which is no peak.
    assert_eq!(warned(&sweep(1.2, 2.8, 7, damping)), None);
    // Several at once: the odd multiples of f₁ up to 6 f₁.
    let w = warned(&sweep(0.2, 6.1, 14, damping)).unwrap();
    let near: Vec<f64> = numbers(&w).into_iter().step_by(2).collect();
    eprintln!("wide sweep: {w}");
    assert_eq!(near.len(), 3, "{w}");
    for (n, near) in near.iter().enumerate() {
        let mode = (2 * n + 1) as f64 * f1;
        assert!((near - mode).abs() < 0.03 * mode, "{near} against {mode}");
    }
    // Without damping there is no finite factor to name.
    let w = warned(&sweep(0.2, 1.8, 8, Damping::default())).unwrap();
    assert!(!w.contains("times"), "{w}");
}

/// One oscillator, k = 100 N/m and m = 1 kg under 1 N, whatever its damping, is one mode exactly:
/// the peak named between two points is the closed form's, at ω_r √(1 − 2ζ²) and
/// 1 / (2 ζ √(1 − ζ²)) times the static F/k with a dashpot (Craig & Kurdila, §3.2), and damping too
/// heavy for a peak names none.
#[test]
fn a_missed_peak_is_the_closed_form_for_any_damping() {
    let named = |c: f64, from: f64, to: f64| {
        let r = solve(&oscillator(100.0, 1.0, c, Harmonic::new(from / (2.0 * PI), to / (2.0 * PI), 2), &[("push", 1.0, 0.0)]), "Shake");
        let largest = response(&r, 0, 0).iter().map(|(_, x, y)| (x * x + y * y).sqrt()).fold(0.0, f64::max);
        let w = r.warnings.iter().find(|w| w.contains("steps over a resonance"))?.clone();
        let numbers: Vec<f64> = w.split([' ', '(']).filter_map(|t| t.parse().ok()).collect();
        Some((numbers[0] * 2.0 * PI, numbers[1] * largest))
    };
    for zeta in [0.01f64, 0.05, 0.2, 0.4] {
        let (at, size) = named(20.0 * zeta, 2.0, 20.0).unwrap_or_else(|| panic!("ζ {zeta} names nothing"));
        let (peak, exact) = (10.0 * (1.0 - 2.0 * zeta * zeta).sqrt(), 0.01 / (2.0 * zeta * (1.0 - zeta * zeta).sqrt()));
        eprintln!("ζ {zeta}: {at:.4} rad/s and {size:.5} m named, {peak:.4} and {exact:.5} exact");
        // The factor is written to one decimal.
        assert!((at - peak).abs() < 1e-3 * peak && (size - exact).abs() < 0.05 * exact, "{at} {size}");
    }
    // A natural frequency past the points (10 against 9.9 rad/s), its peak at 7.07 between them.
    let (at, size) = named(10.0, 2.0, 9.9).unwrap();
    assert!((at - 50.0f64.sqrt()).abs() < 5e-3 && (size - 0.01 / 0.75f64.sqrt()).abs() < 5e-4, "{at} {size}");
    // Neither the size of the load nor a frequency far from everyday ones changes what is said.
    let tiny = |k: f64, force: f64, from: f64, to: f64| {
        let harmonic =
            Harmonic { damping: Damping { structural: 0.01, ..Damping::default() }, ..Harmonic::new(from / (2.0 * PI), to / (2.0 * PI), 2) };
        let r = solve(&oscillator(k, 1.0, 0.0, harmonic, &[("push", force, 0.0)]), "Shake");
        r.warnings.iter().find(|w| w.contains("steps over a resonance")).cloned().unwrap()
    };
    assert_eq!(tiny(100.0, 1e-81, 2.0, 20.0), tiny(100.0, 1.0, 2.0, 20.0));
    assert!(tiny(1e-14, 1.0, 2e-8, 2e-7).contains("near 1.592e-8 Hz"), "{}", tiny(1e-14, 1.0, 2e-8, 2e-7));
    // ζ = 0.65 between 5 and 20 rad/s (its peak, at 3.9, lies below), and critical damping.
    assert_eq!(named(13.0, 5.0, 20.0), None);
    assert_eq!(named(20.0, 0.2 * PI, 8.0 * PI), None);
}

/// Rayleigh damping α = 0.02 ω₁, β = 0.02/ω₁ damps the first mode by ζ₁ = α/(2ω₁) + βω₁/2 = 0.02,
/// Q = 1/(2ζ₁) = 25. At f₁ the first mode's term of the modal sum is −i φ(L)² F/(2ζ₁ω₁²), Q times
/// its static share φ(L)² F/ω₁²; the other modes, damped as well, add about 2e-4 of it (mode r
/// adds about (α + βω_r²)ω₁ φ(L)² F/(ω_r² − ω₁²)², and φ_r(L)² = 2/(ρAL) for every mode of the
/// bar), so |Y(L)| / (φ(L)² F/ω₁²) = 25 within 1e-3. A sweep from 0.9 f₁ to 1.1 f₁ peaks at f₁
/// (viscous damping moves the peak by ζ² = 4e-4 of f₁, much less than the 1 % steps).
#[test]
fn rayleigh_damping_gives_the_first_modes_quality_factor() {
    let (f1, phi) = first_mode(&bar(Harmonic::new(1.0, 1.0, 1)));
    let w1 = 2.0 * PI * f1;
    let damping = Damping { alpha: 0.02 * w1, beta: 0.02 / w1, structural: 0.0 };
    let r = solve(&bar(Harmonic { damping, ..Harmonic::new(f1, f1, 1) }), "Shake");
    let (_, x, y) = response(&r, tip(&r), 0)[0];
    let share = phi * phi * F / (w1 * w1);
    let q = -y / share;
    eprintln!("Rayleigh damping at f₁ = {f1:.4} Hz: Q {q:.6} vs 1/(2ζ₁) 25; in-phase part {:.2e} of |U|", x.abs() / y.abs());
    assert!((q - 25.0).abs() < 1e-3 * 25.0, "{q}");
    let r = solve(&bar(Harmonic { damping, ..Harmonic::new(0.9 * f1, 1.1 * f1, 21) }), "Shake");
    let size: Vec<f64> = response(&r, tip(&r), 0).iter().map(|(_, x, y)| (x * x + y * y).sqrt()).collect();
    let peak = (0..size.len()).max_by(|a, b| size[*a].total_cmp(&size[*b])).unwrap();
    assert_eq!(peak, 10);
}

/// A block cantilever of hex8 elements (incompatible modes), every kind of damping, a phased end
/// force and a dashpot at the tip: the response is the same bit for bit on 1 and on 4 threads.
#[test]
fn threads_change_nothing() {
    let mut g = grid([8, 2, 2], ElementKind::Hex8, |p| [8.0 * p[0], p[1], p[2]]);
    let damping = Damping { alpha: 0.5, beta: 1e-4, structural: 0.02 };
    g.define(iso(1000.0, 0.3), Some(1.0), incompatible(), Procedure::Harmonic(Harmonic { damping, ..Harmonic::new(0.01, 0.2, 5) }));
    g.fixed("root", |p| p[0] == 0.0);
    g.node_set("tip", |p| p[0] == 1.0);
    g.load("down", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total });
    g.load("side", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.5, 0.0], distribution: Distribution::Total });
    g.model
        .add_spring("damper", Spring::Dashpot { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(3), coefficient: 0.3 })
        .unwrap();
    let mut step = g.model.step("Step").unwrap().clone();
    let Procedure::Harmonic(h) = &mut step.procedure else { panic!("harmonic") };
    h.phases = vec![LoadPhase { load: "side".into(), phase: 1.0 }];
    g.model.replace_step(step).unwrap();
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            solve_harmonic(&g.model, None, &HarmonicOptions { mass: MassKind::Consistent }, &Limits::default()).unwrap()
        })
    };
    let bits = |r: &HarmonicResult| -> Vec<u64> {
        r.frames.iter().flat_map(|f| f.displacement.iter().chain(&f.displacement_imag).flatten().map(|v| v.to_bits()).collect::<Vec<_>>()).collect()
    };
    let one = run(1);
    let four = run(4);
    assert_eq!(bits(&one), bits(&four));
    assert_eq!(one, four);
    assert!(one.frames.iter().all(|f| f.displacement_imag.iter().any(|v| v[2] != 0.0)), "damping and the phase make it complex");
    // The lumped mass solves too, to another answer.
    let lumped = solve_harmonic(&g.model, None, &HarmonicOptions { mass: MassKind::Lumped }, &Limits::default()).unwrap();
    assert_ne!(bits(&lumped), bits(&one));
}

/// What the solver cannot do, or may not, is an error that says so: a frequency at an undamped
/// natural frequency names it; a prescribed motion is not supported yet; the caps on degrees of
/// freedom, factor entries and result values hold; a cancelled job stops.
#[test]
fn errors_name_the_problem() {
    // k − mω² is exactly zero when k = ω² m is computed as the solver computes it.
    let f = 2.0;
    let w = 2.0 * PI * f;
    let model = oscillator(w * w, 1.0, 0.0, Harmonic::new(f, f, 1), &[("F", 1.0, 0.0)]);
    let e = solve_harmonic(&model, None, &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(&e, Error::Singular(m) if m.contains("unbounded at 2 Hz") && m.contains("add damping")), "{e}");
    // With a little damping it is bounded: |U| = F/(cω).
    let damped = oscillator(w * w, 1.0, 0.1, Harmonic::new(f, f, 1), &[("F", 1.0, 0.0)]);
    let r = solve(&damped, "Shake");
    let (_, x, y) = response(&r, 0, 0)[0];
    assert!(((x * x + y * y).sqrt() - 1.0 / (0.1 * w)).abs() < 1e-9 / (0.1 * w));

    // A prescribed motion (base excitation) is refused by the model check and the solver.
    let mut moved = bar(Harmonic::new(10.0, 10.0, 1));
    moved
        .add_boundary_condition(
            "shake",
            BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(1e-3), None, None, None, None, None] },
        )
        .unwrap();
    moved.set_boundary_condition_active("Shake", "shake", true).unwrap();
    let e = solve_harmonic(&moved, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("base excitation") && e.contains("not supported yet"), "{e}");

    let m = bar(Harmonic::new(10.0, 100.0, 10));
    let options = HarmonicOptions::default();
    let limit = |limits: Limits| solve_harmonic(&m, Some("Shake"), &options, &limits).unwrap_err();
    assert!(matches!(limit(Limits { max_dofs: 3, ..Limits::default() }), Error::Limit(_)));
    assert!(matches!(limit(Limits { max_factor_entries: 1, ..Limits::default() }), Error::Limit(_)));
    // 41 nodes × 6 values × 10 frequencies = 2460 values.
    let e = limit(Limits { max_result_values: 2459, ..Limits::default() });
    assert!(matches!(&e, Error::Limit(m) if m.contains("2460 values")), "{e}");
    assert!(solve_harmonic(&m, Some("Shake"), &options, &Limits { max_result_values: 2460, ..Limits::default() }).is_ok());
    // Not a harmonic step.
    assert!(matches!(solve_harmonic(&m, Some("Pull"), &options, &Limits::default()), Err(Error::Model(_))));
    // A temperature load has no harmonic meaning yet.
    let mut warm = m.clone();
    warm.add_load("warm", Load::Temperature { target: Target::Set("line".into()), value: 300.0 }).unwrap();
    warm.set_load_active("Shake", "warm", true).unwrap();
    assert!(matches!(solve_harmonic(&warm, Some("Shake"), &options, &Limits::default()), Err(Error::NotSupported(_))));
    // A cancelled job stops before it starts (between frequencies: the engine's
    // `harmonic_stops_between_frequencies`).
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    fieldcraft_model::progress::scoped(Some(progress), || {
        assert!(matches!(solve_harmonic(&m, Some("Shake"), &options, &Limits::default()), Err(Error::Model(fieldcraft_model::Error::Cancelled))));
    });
}
