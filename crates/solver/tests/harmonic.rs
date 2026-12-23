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

    // A nonzero prescribed displacement BC is refused by the model check and the solver, pointing
    // to `base_excitation` with `method: "modal"`.
    let mut moved = bar(Harmonic::new(10.0, 10.0, 1));
    moved
        .add_boundary_condition(
            "shake",
            BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(1e-3), None, None, None, None, None] },
        )
        .unwrap();
    moved.set_boundary_condition_active("Shake", "shake", true).unwrap();
    let e = solve_harmonic(&moved, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("not supported yet") && e.contains("base_excitation") && e.contains("modal"), "{e}");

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

/// Build an SDOF spring–mass oscillator shaken through its fixed base (node 1 fixed, node 2 with
/// mass `m` along X connected to node 1 by spring `k`, Y/Z held on node 2).
fn base_sdof(k: f64, m: f64, harmonic: Harmonic) -> Model {
    let mut model = Model::default();
    model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_set("mass", Set { nodes: vec![2], ..Set::default() }).unwrap();
    model
        .add_spring(
            "kx",
            Spring::Spring {
                first: Target::Set("base".into()),
                second: Some(Target::Set("mass".into())),
                direction: Direction::Dof(1),
                stiffness: k,
            },
        )
        .unwrap();
    model.add_mass("m", PointMass { target: Target::Set("mass".into()), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
    model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    model
        .add_boundary_condition(
            "guide",
            BoundaryCondition::Displacement { target: Target::Set("mass".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
    let mut step = Step::new("Shake", Procedure::Harmonic(harmonic));
    step.boundary_conditions = ["fix".into(), "guide".into()].into();
    model.add_step(step, None).unwrap();
    model
}

/// Complex division `(a + ib) / (c + id)`.
fn cdiv((ar, ai): (f64, f64), (cr, ci): (f64, f64)) -> (f64, f64) {
    let d = cr * cr + ci * ci;
    ((ar * cr + ai * ci) / d, (ai * cr - ar * ci) / d)
}

/// SDOF oscillator shaken by the base (acceleration, displacement relative & total, velocity):
/// every frequency matches the exact closed-form amplitude and phase to 1e-12.
#[test]
fn sdof_base_excitation_amplitude_and_phase_exact() {
    let (k, m, zeta) = (400.0_f64, 2.5_f64, 0.05_f64);
    let wn = (k / m).sqrt();
    let fn_hz = wn / (2.0 * PI);

    // 1. Base acceleration a_b cos(ωt + φ) with relative displacement output.
    let (ab, phase) = (4.0_f64, 0.35_f64);
    let modal = ModalHarmonic { damping_ratio: Some(zeta), ..ModalHarmonic::new(1) };
    let h_acc = Harmonic {
        spacing: Spacing::Log,
        method: HarmonicMethod::Modal(modal.clone()),
        base_excitation: Some(BaseExcitation { kind: BaseExcitationKind::Acceleration, vector: [ab, 0.0, 0.0], phase, output: BaseOutput::Relative }),
        ..Harmonic::new(0.5, 8.0, 9)
    };
    let r_acc = solve(&base_sdof(k, m, h_acc), "Shake");
    let mass_idx = r_acc.nodes.binary_search(&2).unwrap();
    let base_idx = r_acc.nodes.binary_search(&1).unwrap();
    for (f, x, y) in response(&r_acc, mass_idx, 0) {
        let w = 2.0 * PI * f;
        let num = (-ab * phase.cos(), -ab * phase.sin());
        let den = (wn * wn - w * w, 2.0 * zeta * wn * w);
        let (want_x, want_y) = cdiv(num, den);
        let (want_amp, want_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(want_x, want_y);
        let (got_amp, got_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
        assert!((got_amp - want_amp).abs() <= 1e-12 * want_amp, "acc {f} Hz: {got_amp} vs {want_amp}");
        assert!((got_phase - want_phase).abs() <= 1e-12, "acc {f} Hz phase: {got_phase} vs {want_phase}");
    }
    assert!(r_acc.frames.iter().all(|f| f.displacement[base_idx] == [0.0; 3] && f.displacement_imag[base_idx] == [0.0; 3]));

    // At resonance, |U_rel| = a_b / (2 ζ ω_n²).
    let h_res = Harmonic {
        method: HarmonicMethod::Modal(modal.clone()),
        base_excitation: Some(BaseExcitation {
            kind: BaseExcitationKind::Acceleration,
            vector: [ab, 0.0, 0.0],
            phase: 0.0,
            output: BaseOutput::Relative,
        }),
        ..Harmonic::new(fn_hz, fn_hz, 1)
    };
    let r_res = solve(&base_sdof(k, m, h_res), "Shake");
    let (_, x, y) = response(&r_res, mass_idx, 0)[0];
    let (amp, ph) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
    let want_res = ab / (2.0 * zeta * wn * wn);
    assert!((amp - want_res).abs() <= 1e-12 * want_res, "resonance {amp} vs {want_res}");
    assert!((ph - PI / 2.0).abs() <= 1e-12, "resonance phase {ph} vs π/2");

    // 2. Base displacement u_b cos(ωt): relative and total (transmissibility) outputs.
    let ub = 0.01_f64;
    for output in [BaseOutput::Relative, BaseOutput::Total] {
        let h_disp = Harmonic {
            spacing: Spacing::Log,
            method: HarmonicMethod::Modal(modal.clone()),
            base_excitation: Some(BaseExcitation { kind: BaseExcitationKind::Displacement, vector: [ub, 0.0, 0.0], phase: 0.0, output }),
            ..Harmonic::new(0.5, 8.0, 9)
        };
        let r = solve(&base_sdof(k, m, h_disp), "Shake");
        for (f, x, y) in response(&r, mass_idx, 0) {
            let w = 2.0 * PI * f;
            let (want_x, want_y) = match output {
                BaseOutput::Relative => cdiv((w * w * ub, 0.0), (wn * wn - w * w, 2.0 * zeta * wn * w)),
                BaseOutput::Total => cdiv((wn * wn * ub, 2.0 * zeta * wn * w * ub), (wn * wn - w * w, 2.0 * zeta * wn * w)),
            };
            let (want_amp, want_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(want_x, want_y);
            let (got_amp, got_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
            assert!((got_amp - want_amp).abs() <= 1e-12 * want_amp, "{output:?} {f} Hz: {got_amp} vs {want_amp}");
            assert!((got_phase - want_phase).abs() <= 1e-12, "{output:?} {f} Hz phase: {got_phase} vs {want_phase}");
        }
        // In Total output, the fixed base node moves rigidly by [ub, 0, 0].
        if output == BaseOutput::Total {
            assert!(r.frames.iter().all(|fr| (fr.displacement[base_idx][0] - ub).abs() <= 1e-15 && fr.displacement_imag[base_idx][0] == 0.0));
        }
    }

    // 3. Base velocity v_b cos(ωt): relative displacement U_rel = -i ω v_b / (ω_n² - ω² + 2i ζ ω_n ω).
    let vb = 0.5_f64;
    let h_vel = Harmonic {
        method: HarmonicMethod::Modal(modal),
        base_excitation: Some(BaseExcitation {
            kind: BaseExcitationKind::Velocity,
            vector: [vb, 0.0, 0.0],
            phase: 0.0,
            output: BaseOutput::Relative,
        }),
        ..Harmonic::new(0.5, 8.0, 5)
    };
    let r_vel = solve(&base_sdof(k, m, h_vel), "Shake");
    for (f, x, y) in response(&r_vel, mass_idx, 0) {
        let w = 2.0 * PI * f;
        let (want_x, want_y) = cdiv((0.0, -w * vb), (wn * wn - w * w, 2.0 * zeta * wn * w));
        let (want_amp, want_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(want_x, want_y);
        let (got_amp, got_phase) = fieldcraft_solver::harmonic::amplitude_and_phase(x, y);
        assert!((got_amp - want_amp).abs() <= 1e-12 * want_amp, "vel {f} Hz");
        assert!((got_phase - want_phase).abs() <= 1e-12, "vel {f} Hz phase");
    }
}

/// Cantilever beam (20 Beam2 elements) shaken at the base along Z with distinct per-mode damping
/// ratios ζ_r: matches the exact modal superposition sum at every mode and shows each mode's own
/// resonance peak and quality factor.
#[test]
fn cantilever_base_excitation_with_per_mode_damping() {
    let length = 2.0;
    let n_elem = 20u32;
    let dx = length / f64::from(n_elem);
    let build = |procedure: Procedure| -> Model {
        let mut model = Model::default();
        for i in 0..=n_elem {
            model.set_node(i + 1, [f64::from(i) * dx, 0.0, 0.0]).unwrap();
        }
        for i in 1..=n_elem {
            model.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
        }
        model.add_set("all", Set { elements: (1..=n_elem).collect(), ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 2.0e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
            )
            .unwrap();
        // Slender rectangular section (width 0.1 along Y, height 0.04 along Z): lowest two modes
        // are both Z-bending (f1 and f2 separated from Y-bending).
        model
            .add_section(
                "beam",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.1, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        let mut step = Step::new("Shake", procedure);
        step.boundary_conditions.insert("clamp".into());
        model.add_step(step, None).unwrap();
        model
    };

    let freq_model = build(Procedure::Frequency { modes: 6, min_hz: None, max_hz: None });
    let modes = solve_frequency(&freq_model, Some("Shake"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    // Mode 0 is 1st Z-bending, mode 2 is 2nd Z-bending (mode 1 is 1st Y-bending).
    let z_modes: Vec<usize> = modes.modes.iter().enumerate().filter(|(_, m)| m.participation[2].abs() > 1e-6).map(|(i, _)| i).collect();
    assert!(z_modes.len() >= 2, "expected at least 2 Z-bending modes");
    let (m1, m2) = (z_modes[0], z_modes[1]);
    let (f1, f2) = (modes.modes[m1].frequency, modes.modes[m2].frequency);

    let mut per_mode = vec![0.04; 6];
    per_mode[m1] = 0.01;
    per_mode[m2] = 0.02;
    let az = 9.81;

    // Evaluate at f1, midpoint, f2, and above f2.
    let mid_hz = 0.5 * (f1 + f2);
    let mut harm = build(Procedure::Harmonic(Harmonic {
        method: HarmonicMethod::Modal(ModalHarmonic { modal_damping: per_mode.clone(), ..ModalHarmonic::new(6) }),
        base_excitation: Some(BaseExcitation {
            kind: BaseExcitationKind::Acceleration,
            vector: [0.0, 0.0, az],
            phase: 0.0,
            output: BaseOutput::Relative,
        }),
        ..Harmonic::new(f1, 1.2 * f2, 2)
    }));
    // Solve once at f1 and once at f2 for exact frequency checks, plus a sweep over f1 ± 10%.
    let solve_at = |f: f64| {
        let mut hm = harm.clone();
        let mut step = hm.step("Shake").unwrap().clone();
        let Procedure::Harmonic(h) = &mut step.procedure else { unreachable!() };
        h.start_hz = f;
        h.stop_hz = f;
        h.points = 1;
        hm.replace_step(step).unwrap();
        solve(&hm, "Shake")
    };

    let tip_idx = modes.nodes.binary_search(&(n_elem + 1)).unwrap();
    for (label, f) in [("f1", f1), ("mid", mid_hz), ("f2", f2)] {
        let r = solve_at(f);
        let (_, gx, gy) = response(&r, tip_idx, 2)[0];
        let w = 2.0 * PI * f;
        let (mut wx, mut wy) = (0.0, 0.0);
        for (idx, mode) in modes.modes.iter().enumerate() {
            let wr = 2.0 * PI * mode.frequency;
            let p = -az * mode.participation[2] * mode.shape[tip_idx][2];
            let (rx, ry) = cdiv((p, 0.0), (wr * wr - w * w, 2.0 * per_mode[idx] * wr * w));
            wx += rx;
            wy += ry;
        }
        let want_amp = (wx * wx + wy * wy).sqrt();
        let got_amp = (gx * gx + gy * gy).sqrt();
        assert!((gx - wx).abs() <= 1e-10 * want_amp && (gy - wy).abs() <= 1e-10 * want_amp, "{label}: ({gx}, {gy}) vs ({wx}, {wy})");
        eprintln!("cantilever base at {label} ({f:.2} Hz): |U_tip| = {got_amp:.6e} m");
    }

    // Verify per-mode damping actually governs mode 2 independently of mode 1: changing ζ_m2 from
    // 0.02 to 0.005 multiplies the resonant peak at f2 by ~4×.
    let r_heavy = solve_at(f2);
    let mut per_mode_light = per_mode.clone();
    per_mode_light[m2] = 0.005;
    let mut step = harm.step("Shake").unwrap().clone();
    if let Procedure::Harmonic(h) = &mut step.procedure {
        h.start_hz = f2;
        h.stop_hz = f2;
        h.points = 1;
        if let HarmonicMethod::Modal(m) = &mut h.method {
            m.modal_damping = per_mode_light;
        }
    }
    harm.replace_step(step).unwrap();
    let r_light = solve(&harm, "Shake");
    let (_, hx, hy) = response(&r_heavy, tip_idx, 2)[0];
    let (_, lx, ly) = response(&r_light, tip_idx, 2)[0];
    let amp_heavy = (hx * hx + hy * hy).sqrt();
    let amp_light = (lx * lx + ly * ly).sqrt();
    assert!((amp_light / amp_heavy - 4.0).abs() < 0.05, "per-mode Q ratio: {amp_light} vs 4 × {amp_heavy}");
    assert!((ly.abs() / hy.abs() - 4.0).abs() < 0.02, "per-mode quadrature Q ratio: {ly} vs 4 × {hy}");
}

/// Modal harmonic with external loads matches direct harmonic when all modes and identical Rayleigh
/// damping are used, is bit-for-bit identical across thread counts, and refuses unsupported cases.
#[test]
fn modal_harmonic_matches_direct_is_deterministic_and_refuses_bad_inputs() {
    let damping = Damping { alpha: 0.4, beta: 1e-5, structural: 0.02 };
    let mut m_direct = bar(Harmonic { damping, ..Harmonic::new(100.0, 500.0, 5) });
    let mut m_modal = m_direct.clone();
    let mut step = m_modal.step("Shake").unwrap().clone();
    step.procedure =
        Procedure::Harmonic(Harmonic { damping, method: HarmonicMethod::Modal(ModalHarmonic::new(40)), ..Harmonic::new(100.0, 500.0, 5) });
    m_modal.replace_step(step).unwrap();

    let direct = solve(&m_direct, "Shake");
    let modal_1 = fieldcraft_parallel::with_threads(1, || solve(&m_modal, "Shake"));
    let modal_4 = fieldcraft_parallel::with_threads(4, || solve(&m_modal, "Shake"));
    assert_eq!(modal_1, modal_4);
    let tip_idx = tip(&direct);
    for (fd, fm) in direct.frames.iter().zip(&modal_1.frames) {
        let (dx, dy) = (fd.displacement[tip_idx][0], fd.displacement_imag[tip_idx][0]);
        let (mx, my) = (fm.displacement[tip_idx][0], fm.displacement_imag[tip_idx][0]);
        let mag = (dx * dx + dy * dy).sqrt();
        assert!((dx - mx).abs() <= 1e-4 * mag && (dy - my).abs() <= 1e-4 * mag, "{} Hz: direct ({dx}, {dy}) vs modal ({mx}, {my})", fd.frequency);
    }

    // Undamped modal harmonic at resonance refuses cleanly.
    let (k, m) = (400.0_f64, 2.5_f64);
    let fn_hz = (k / m).sqrt() / (2.0 * PI);
    let undamped = base_sdof(
        k,
        m,
        Harmonic {
            method: HarmonicMethod::Modal(ModalHarmonic::new(1)),
            base_excitation: Some(BaseExcitation {
                kind: BaseExcitationKind::Acceleration,
                vector: [1.0, 0.0, 0.0],
                phase: 0.0,
                output: BaseOutput::Relative,
            }),
            ..Harmonic::new(fn_hz, fn_hz, 1)
        },
    );
    let err = solve_harmonic(&undamped, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(&err, Error::Singular(msg) if msg.contains("unbounded")), "{err}");

    // Dashpots refused in modal harmonic.
    m_modal
        .add_spring("c", Spring::Dashpot { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(1), coefficient: 1.0 })
        .unwrap();
    let err = solve_harmonic(&m_modal, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(&err, Error::NotSupported(msg) if msg.contains("dashpots")), "{err}");

    // Too few modal_damping entries refused.
    let mut s_few = m_direct.step("Shake").unwrap().clone();
    s_few.procedure = Procedure::Harmonic(Harmonic {
        method: HarmonicMethod::Modal(ModalHarmonic { modal_damping: vec![0.02], ..ModalHarmonic::new(40) }),
        ..Harmonic::new(100.0, 100.0, 1)
    });
    m_direct.replace_step(s_few).unwrap();
    let err = solve_harmonic(&m_direct, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(&err, Error::Invalid(msg) if msg.contains("modal_damping has 1 entries")), "{err}");

    // Direct method with base_excitation refused.
    let mut bad_direct = base_sdof(
        k,
        m,
        Harmonic {
            base_excitation: Some(BaseExcitation {
                kind: BaseExcitationKind::Acceleration,
                vector: [1.0, 0.0, 0.0],
                phase: 0.0,
                output: BaseOutput::Relative,
            }),
            ..Harmonic::new(1.0, 1.0, 1)
        },
    );
    let err = solve_harmonic(&bad_direct, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(err.to_string().contains("modal superposition"), "{err}");
    // Model check catches direct + base_excitation as an error too.
    assert!(bad_direct.resolve().is_err());
    // Replacing with modal works.
    let mut s_ok = bad_direct.step("Shake").unwrap().clone();
    if let Procedure::Harmonic(h) = &mut s_ok.procedure {
        h.method = HarmonicMethod::Modal(ModalHarmonic { damping_ratio: Some(0.02), ..ModalHarmonic::new(1) });
    }
    bad_direct.replace_step(s_ok).unwrap();
    assert!(solve_harmonic(&bad_direct, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).is_ok());
}

/// Truncated or `min_hz`-windowed modal base excitation reports the captured effective modal
/// mass share when below `EFFECTIVE_MASS_WARNING_THRESHOLD`, while a basis capturing ≥ 90% stays
/// silent; supported wide-spectrum elastic modes (`shift == 0`) are never misclassified as rigid,
/// and a free body with only rigid-body modes extracted is cleanly classified as rigid.
#[test]
fn truncated_modal_base_excitation_warns_of_effective_mass_and_classifies_rigid_modes() {
    // Planar Euler-Bernoulli cantilever (20 beam2 elements, Uz & Ry free only): mode 1 carries
    // 61.3% of Z mass, modes 1..=6 carry 93.3% (≥ 90%).
    let n_elem = 20u32;
    let length = 1.0;
    let dx = length / f64::from(n_elem);
    let build_cantilever = |modal: ModalHarmonic| -> Model {
        let mut model = Model::default();
        for i in 0..=n_elem {
            model.set_node(i + 1, [f64::from(i) * dx, 0.0, 0.0]).unwrap();
        }
        for i in 1..=n_elem {
            model.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
        }
        model.add_set("all", Set { elements: (1..=n_elem).collect(), ..Set::default() }).unwrap();
        model.add_set("nodes", Set { nodes: (1..=n_elem + 1).collect(), ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 2.0e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "beam",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.04, height: 0.02 }, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() },
                    reference_point: None,
                },
            )
            .unwrap();
        model
            .add_boundary_condition(
                "plane",
                BoundaryCondition::Displacement {
                    target: Target::Set("nodes".into()),
                    values: [Some(0.0), Some(0.0), None, Some(0.0), None, Some(0.0)],
                },
            )
            .unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        let mut step = Step::new(
            "Shake",
            Procedure::Harmonic(Harmonic {
                method: HarmonicMethod::Modal(modal),
                base_excitation: Some(BaseExcitation {
                    kind: BaseExcitationKind::Acceleration,
                    vector: [0.0, 0.0, 1.0],
                    phase: 0.0,
                    output: BaseOutput::Relative,
                }),
                ..Harmonic::new(10.0, 10.0, 1)
            }),
        );
        step.boundary_conditions = ["plane".into(), "clamp".into()].into();
        model.add_step(step, None).unwrap();
        model
    };

    // 1. Truncated to 1 mode (~61.3% along Z < 90%): warns with exact axis share.
    let one_mode = solve(&build_cantilever(ModalHarmonic { damping_ratio: Some(0.02), ..ModalHarmonic::new(1) }), "Shake");
    assert!(
        one_mode.warnings.iter().any(|w| w.contains("Z: 61.3%") && w.contains("below 90% along Z")),
        "expected effective mass warning for 1-mode cantilever: {:?}",
        one_mode.warnings
    );

    // 2. min_hz = 25 Hz drops the 16.3 Hz fundamental mode (~32.9% captured over modes 2..=7 < 90%).
    let windowed = solve(&build_cantilever(ModalHarmonic { min_hz: Some(25.0), damping_ratio: Some(0.02), ..ModalHarmonic::new(6) }), "Shake");
    assert!(
        windowed.warnings.iter().any(|w| w.contains("Z: 32.9%") && w.contains("below 90% along Z")),
        "expected effective mass warning when min_hz drops low modes: {:?}",
        windowed.warnings
    );

    // 3. 6 planar Z-bending modes (~93.3% ≥ 90%): no effective mass truncation warning.
    let sufficient = solve(&build_cantilever(ModalHarmonic { damping_ratio: Some(0.02), ..ModalHarmonic::new(6) }), "Shake");
    assert!(
        !sufficient.warnings.iter().any(|w| w.contains("total translational mass")),
        "unexpected effective mass warning at 93.3%: {:?}",
        sufficient.warnings
    );

    // 4. Supported wide-spectrum model (λ_1 = 1, λ_2 = 1e10, so λ_1 / λ_2 = 1e-10 < TOLERANCE):
    // K_ff is positive definite (shift == 0), so mode 1 is elastic and responds accurately.
    let mut wide = Model::default();
    wide.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    wide.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    wide.set_node(3, [2.0, 0.0, 0.0]).unwrap();
    wide.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
    wide.add_set("soft", Set { nodes: vec![2], ..Set::default() }).unwrap();
    wide.add_set("stiff", Set { nodes: vec![3], ..Set::default() }).unwrap();
    wide.add_set("free", Set { nodes: vec![2, 3], ..Set::default() }).unwrap();
    wide.add_spring(
        "k_soft",
        Spring::Spring { first: Target::Set("base".into()), second: Some(Target::Set("soft".into())), direction: Direction::Dof(1), stiffness: 1.0 },
    )
    .unwrap();
    wide.add_spring(
        "k_stiff",
        Spring::Spring {
            first: Target::Set("base".into()),
            second: Some(Target::Set("stiff".into())),
            direction: Direction::Dof(1),
            stiffness: 1.0e10,
        },
    )
    .unwrap();
    wide.add_mass("m_soft", PointMass { target: Target::Set("soft".into()), mass: Some(Mass::Isotropic(1.0)), inertia: None }).unwrap();
    wide.add_mass("m_stiff", PointMass { target: Target::Set("stiff".into()), mass: Some(Mass::Isotropic(1.0)), inertia: None }).unwrap();
    wide.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    wide.add_boundary_condition(
        "guide",
        BoundaryCondition::Displacement { target: Target::Set("free".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    let f_test = 1.0 / (2.0 * PI); // ω = 1 rad/s = ω_1 of soft mode
    let zeta = 0.05;
    let mut wide_step = Step::new(
        "Shake",
        Procedure::Harmonic(Harmonic {
            method: HarmonicMethod::Modal(ModalHarmonic { damping_ratio: Some(zeta), ..ModalHarmonic::new(2) }),
            base_excitation: Some(BaseExcitation {
                kind: BaseExcitationKind::Acceleration,
                vector: [1.0, 0.0, 0.0],
                phase: 0.0,
                output: BaseOutput::Relative,
            }),
            ..Harmonic::new(f_test, f_test, 1)
        }),
    );
    wide_step.boundary_conditions = ["fix".into(), "guide".into()].into();
    wide.add_step(wide_step, None).unwrap();
    let r_wide = solve(&wide, "Shake");
    assert!(!r_wide.warnings.iter().any(|w| w.contains("rigid-body")), "supported soft mode must not be skipped: {:?}", r_wide.warnings);
    let soft_idx = r_wide.nodes.binary_search(&2).unwrap();
    let (_, rx, ry) = response(&r_wide, soft_idx, 0)[0];
    let (amp, _) = fieldcraft_solver::harmonic::amplitude_and_phase(rx, ry);
    let want = 1.0 / (2.0 * zeta); // |U_rel| = a_b / (2 ζ ω_1²) = 10.0 m
    assert!((amp - want).abs() <= 1e-10 * want, "soft supported mode amplitude {amp} vs {want}");

    // 5. Free-free 1D-guided bar with `modes: 1` (only the rigid translation is extracted):
    // rigid_eigenvalue_floor classifies it as rigid even with no elastic mode in the basis.
    let mut free_bar = Model::default();
    let n_rod = 10u32;
    for i in 0..=n_rod {
        free_bar.set_node(i + 1, [L * f64::from(i) / f64::from(n_rod), 0.0, 0.0]).unwrap();
    }
    for i in 1..=n_rod {
        free_bar.set_element(i, ElementKind::Rod2, vec![i, i + 1]).unwrap();
    }
    free_bar.add_set("bar", Set { elements: (1..=n_rod).collect(), ..Set::default() }).unwrap();
    free_bar.add_set("line", Set { nodes: (1..=n_rod + 1).collect(), ..Set::default() }).unwrap();
    free_bar
        .add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: E, poisson: 0.3 }), density: Some(RHO), ..Material::default() })
        .unwrap();
    free_bar
        .add_section(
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
    free_bar
        .add_boundary_condition(
            "line",
            BoundaryCondition::Displacement { target: Target::Set("line".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
    let mut free_step = Step::new(
        "Shake",
        Procedure::Harmonic(Harmonic {
            method: HarmonicMethod::Modal(ModalHarmonic { damping_ratio: Some(0.02), ..ModalHarmonic::new(1) }),
            base_excitation: Some(BaseExcitation {
                kind: BaseExcitationKind::Acceleration,
                vector: [1.0, 0.0, 0.0],
                phase: 0.0,
                output: BaseOutput::Relative,
            }),
            ..Harmonic::new(10.0, 10.0, 1)
        }),
    );
    free_step.boundary_conditions.insert("line".into());
    free_bar.add_step(free_step, None).unwrap();
    let err = solve_harmonic(&free_bar, Some("Shake"), &HarmonicOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(&err, Error::Invalid(msg) if msg.contains("no elastic modes")), "{err}");
}

/// Rigid mode with active external force alongside orthogonal elastic base excitation:
/// the rigid X mode keeps its external-load response `-F / ω²`, base excitation acts only on
/// elastic modes, and captured mass includes the rigid mode so no bogus 0% warning fires.
#[test]
fn rigid_mode_preserves_external_load_alongside_base_excitation() {
    let mut m = Model::default();
    m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m.add_set("mass", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_mass("m", PointMass { target: Target::Set("mass".into()), mass: Some(Mass::Isotropic(1.0)), inertia: None }).unwrap();
    // Free in X (rigid mode), grounded Y spring of stiffness 100 (elastic mode), Z held.
    m.add_spring("ky", Spring::Spring { first: Target::Set("mass".into()), second: None, direction: Direction::Dof(2), stiffness: 100.0 }).unwrap();
    m.add_boundary_condition(
        "hold_z",
        BoundaryCondition::Displacement { target: Target::Set("mass".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_load("fx", Load::Force { target: Target::Set("mass".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();

    let f_hz = 1.0;
    let omega = 2.0 * PI * f_hz;
    let w2 = omega * omega;
    let mut step = Step::new(
        "Combined",
        Procedure::Harmonic(Harmonic {
            method: HarmonicMethod::Modal(ModalHarmonic { damping_ratio: Some(0.05), ..ModalHarmonic::new(2) }),
            base_excitation: Some(BaseExcitation {
                kind: BaseExcitationKind::Acceleration,
                vector: [0.0, 1.0, 0.0],
                phase: 0.0,
                output: BaseOutput::Relative,
            }),
            ..Harmonic::new(f_hz, f_hz, 1)
        }),
    );
    step.boundary_conditions.insert("hold_z".into());
    step.loads.insert("fx".into());
    m.add_step(step, None).unwrap();

    let r = solve(&m, "Combined");
    assert!(
        !r.warnings.iter().any(|w| w.contains("total translational mass")),
        "all modes were extracted; unexpected mass truncation warning: {:?}",
        r.warnings
    );
    let idx = r.nodes.binary_search(&1).unwrap();
    let (_, ux_re, ux_im) = response(&r, idx, 0)[0];
    let want_ux = -1.0 / w2;
    assert!((ux_re - want_ux).abs() < 1e-10, "rigid X force response ux_re = {ux_re} vs {want_ux}");
    assert!(ux_im.abs() < 1e-10, "rigid X force response ux_im = {ux_im}");

    // Elastic Y response: -1 / (k - ω² + i 2 ζ ω √k) with k = 100, ζ = 0.05.
    let (_, uy_re, uy_im) = response(&r, idx, 1)[0];
    let (dr, di) = (100.0 - w2, 2.0 * 0.05 * omega * 10.0);
    let d2 = dr * dr + di * di;
    let (want_uy_re, want_uy_im) = (-dr / d2, di / d2);
    assert!((uy_re - want_uy_re).abs() < 1e-10 && (uy_im - want_uy_im).abs() < 1e-10, "elastic Y ({uy_re}, {uy_im}) vs ({want_uy_re}, {want_uy_im})");

    // Excite along X as well ([1, 1, 0]) with and without the unit X force:
    // relative X response is (f - a_b) / (-ω²) and total X response is f / (-ω²).
    for (name, output, with_load, want_x) in [
        ("BothRel", BaseOutput::Relative, true, 0.0),
        ("BothTot", BaseOutput::Total, true, -1.0 / w2),
        ("BaseOnlyRel", BaseOutput::Relative, false, 1.0 / w2),
        ("BaseOnlyTot", BaseOutput::Total, false, 0.0),
    ] {
        let mut s2 = Step::new(
            name,
            Procedure::Harmonic(Harmonic {
                method: HarmonicMethod::Modal(ModalHarmonic { damping_ratio: Some(0.05), ..ModalHarmonic::new(2) }),
                base_excitation: Some(BaseExcitation { kind: BaseExcitationKind::Acceleration, vector: [1.0, 1.0, 0.0], phase: 0.0, output }),
                ..Harmonic::new(f_hz, f_hz, 1)
            }),
        );
        s2.boundary_conditions.insert("hold_z".into());
        if with_load {
            s2.loads.insert("fx".into());
        }
        m.add_step(s2, None).unwrap();
        let r2 = solve(&m, name);
        let idx2 = r2.nodes.binary_search(&1).unwrap();
        let (_, x_re, x_im) = response(&r2, idx2, 0)[0];
        assert!((x_re - want_x).abs() < 1e-10 && x_im.abs() < 1e-10, "{name}: x=({x_re}, {x_im}) vs ({want_x}, 0)");
    }
}
