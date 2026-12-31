//! Rotating shafts ([`fieldcraft_solver::rotor`]) against closed forms: the whirl of a uniform
//! Timoshenko shaft on pins, an overhung disk with its critical speeds, and a disk on damped
//! springs. Every expected value is a root of an equation written here; nothing comes from another
//! program.

use std::f64::consts::{PI, TAU};

use fieldcraft_model::{
    BeamProfile, BoundaryCondition, Direction, Elastic, ElementKind, Formulation, Mass, Material, Model, PointMass, Procedure, Section, SectionKind,
    Set, Spring, Step, Target,
};
use fieldcraft_solver::{Limits, RotorInput, RotorPoint, RotorResult, Whirl, solve_frequency, solve_rotor};

const FREE: Option<f64> = None;
const HELD: Option<f64> = Some(0.0);
const STEEL: f64 = 210e9;
const POISSON: f64 = 0.3;

fn rpm(n: f64) -> f64 {
    n * TAU / 60.0
}

fn model(density: f64) -> Model {
    let mut m = Model::default();
    let elastic = Elastic::Isotropic { young: STEEL, poisson: POISSON };
    m.add_material("Steel", Material { elastic: Some(elastic), density: Some(density), ..Material::default() }).unwrap();
    m.add_step(Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None }), None).unwrap();
    m
}

/// `n` two-node beams of a round shaft along X, nodes 1 to n + 1; the set `shaft` holds them.
fn shaft(m: &mut Model, n: u32, length: f64, profile: BeamProfile) {
    for i in 0..=n {
        m.set_node(i + 1, [length * f64::from(i) / f64::from(n), 0.0, 0.0]).unwrap();
    }
    for e in 1..=n {
        m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
    }
    m.add_set("shaft", Set { nodes: (1..=n + 1).collect(), elements: (1..=n).collect(), ..Set::default() }).unwrap();
    let kind = SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] };
    let section = Section { set: "shaft".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None };
    m.add_section("shaft", section).unwrap();
}

fn hold(m: &mut Model, name: &str, node: u32, values: [Option<f64>; 6]) {
    m.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
    m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
    m.set_boundary_condition_active("Modes", name, true).unwrap();
}

fn disk(m: &mut Model, node: u32, mass: f64, [polar, across]: [f64; 2]) {
    m.add_set("disk", Set { nodes: vec![node], ..Set::default() }).unwrap();
    let inertia = Some([polar, across, across, 0.0, 0.0, 0.0]);
    m.add_mass("disk", PointMass { target: Target::Set("disk".into()), mass: Some(Mass::Isotropic(mass)), inertia }).unwrap();
}

fn input(speeds: Vec<f64>, modes: usize) -> RotorInput {
    RotorInput {
        rotating: "shaft".into(),
        point: [0.0; 3],
        direction: [1.0, 0.0, 0.0],
        speeds,
        modes,
        basis: None,
        orders: vec![1.0],
        operating: None,
        nodes: Vec::new(),
    }
}

fn run(m: &Model, i: &RotorInput) -> RotorResult {
    solve_rotor(m, None, i, &Limits::default()).unwrap()
}

/// The frequency (rad/s) of the lowest mode at speed `at` that whirls as `whirl`, from the `skip`th.
fn whirling(r: &RotorResult, at: usize, whirl: Whirl, skip: usize) -> f64 {
    let mut f: Vec<f64> =
        r.curves.iter().filter_map(|c| c.points[at].as_ref()).filter(|p| p.whirl == Some(whirl)).map(|p| p.frequency * TAU).collect();
    f.sort_by(f64::total_cmp);
    f[skip]
}

/// The roots of `f` in `from..to`, by sign changes over a fine grid and bisection.
fn roots(f: impl Fn(f64) -> f64, from: f64, to: f64) -> Vec<f64> {
    let n = 20_000;
    let x = |i: usize| from + (to - from) * i as f64 / n as f64;
    let mut out = Vec::new();
    for i in 0..n {
        let (mut a, mut b) = (x(i), x(i + 1));
        if (f(a) > 0.0) == (f(b) > 0.0) {
            continue;
        }
        for _ in 0..200 {
            let c = 0.5 * (a + b);
            if (f(a) > 0.0) == (f(c) > 0.0) { a = c } else { b = c }
        }
        out.push(0.5 * (a + b));
    }
    out
}

fn close(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!((got / want - 1.0).abs() < tolerance, "{what}: {got} vs {want}");
}

/// A uniform shaft on pins. With w = W sin kx and the tilt Θ cos kx, k = nπ/L, turning at ω, the
/// Timoshenko shaft with gyroscopic moments has
/// (κGA k² − ρA ω²)(EI k² + κGA − ρI ω² ± 2ρI Ω ω) = (κGA k)², + for forward whirl. For κGA → ∞ and
/// small ω this is ω² (ρA + ρI k²) ∓ 2Ω ρI k² ω − EI k⁴ = 0, whose values for this shaft
/// (1 m long, ⌀50 mm) are 101.478 Hz at rest and 101.735 and 101.221 Hz at 10 000 rpm.
#[test]
fn a_uniform_shaft_splits_as_the_closed_form() {
    let (length, radius, rho) = (1.0, 0.025, 7850.0);
    let profile = BeamProfile::Circle { radius };
    let p = profile.properties(POISSON);
    let (ei, gas) = (STEEL * p.iy, STEEL / (2.0 * (1.0 + POISSON)) * p.shear_y);
    let (a, i) = (rho * p.area, rho * p.iy);
    let slender = |n: f64, speed: f64| {
        let k2 = (n * PI / length).powi(2);
        let (m, g) = (a + i * k2, speed * i * k2);
        (g + (g * g + m * ei * k2 * k2).sqrt()) / m / TAU
    };
    close(slender(1.0, 0.0), 101.478, 1e-5, "at rest");
    close(slender(1.0, rpm(10_000.0)), 101.735, 1e-5, "forward");
    close(slender(1.0, -rpm(10_000.0)), 101.221, 1e-5, "backward");

    let whirl = |n: f64, speed: f64| {
        let k = n * PI / length;
        let f = |w: f64| (gas * k * k - a * w * w) * (ei * k * k + gas - i * w * w + 2.0 * i * speed * w) - (gas * k).powi(2);
        roots(f, 1.0, 5000.0)[0]
    };
    let mut m = model(rho);
    shaft(&mut m, 24, length, profile);
    hold(&mut m, "left", 1, [HELD, HELD, HELD, HELD, FREE, FREE]);
    hold(&mut m, "right", 25, [FREE, HELD, HELD, FREE, FREE, FREE]);
    let speeds = vec![0.0, rpm(10_000.0), rpm(30_000.0)];
    let r = run(&m, &input(speeds.clone(), 6));
    for (at, speed) in speeds.iter().enumerate().skip(1) {
        for mode in 0..2 {
            let n = mode as f64 + 1.0;
            let (forward, backward) = (whirling(&r, at, Whirl::Forward, mode), whirling(&r, at, Whirl::Backward, mode));
            let (want_f, want_b) = (whirl(n, *speed), whirl(n, -speed));
            close(forward, want_f, 1e-4, "forward");
            close(backward, want_b, 1e-4, "backward");
            // The split, where the mesh's own error cancels.
            close(forward - backward, want_f - want_b, 1e-3, "the split");
        }
    }
    close(r.polar_inertia, 2.0 * i * length, 1e-12, "the polar inertia");
    assert!(r.basis_change < 1e-5, "sin nπx/L alone carries mode n: {}", r.basis_change);

    // At rest the frequencies are the frequency step's.
    let rest = solve_frequency(&m, None, &Default::default(), &Limits::default()).unwrap();
    let mut at_rest: Vec<f64> = r.curves.iter().filter_map(|c| c.points[0].as_ref()).map(|p| p.frequency).collect();
    at_rest.sort_by(f64::total_cmp);
    assert!(!at_rest.is_empty(), "no mode was found at rest");
    for (got, want) in at_rest.iter().zip(&rest.modes) {
        close(*got, want.frequency, 1e-9, "at rest");
    }
    assert!(r.curves.iter().flat_map(|c| c.points[0].as_ref()).all(|p| p.whirl.is_none() && !p.unstable && p.damping == 0.0));

    // Turning the other way changes no frequency, and forward is still with the spin.
    let turned = run(&m, &RotorInput { direction: [-2.0, 0.0, 0.0], ..input(speeds, 6) });
    for whirl in [Whirl::Forward, Whirl::Backward] {
        close(whirling(&turned, 2, whirl, 0), whirling(&r, 2, whirl, 0), 1e-9, "reversed");
    }
}

/// The overhung disk's characteristic equation on a massless clamped shaft with end stiffness
/// k11, k12, k22: (k11 − m ω²)(k22 − I_d ω² + I_p Ω ω) − k12² = 0 for forward whirl, −Ω for
/// backward.
fn overhung(k: [f64; 3], m: f64, [polar, across]: [f64; 2], w: f64, speed: f64) -> f64 {
    (k[0] - m * w * w) * (k[2] - across * w * w + polar * speed * w) - k[1] * k[1]
}

/// A ⌀300 mm disk of 10 kg on a clamped ⌀30 mm shaft of 300 mm. Its closed form with a slender
/// shaft has 45.257 and 239.262 Hz at rest, 23.850 and 67.265 Hz at 12 000 rpm and critical speeds
/// 2401, 3123 and 9388 rpm; the solver is compared with the same equation for a shaft that also
/// shears.
#[test]
fn an_overhung_disk_has_its_four_frequencies_and_critical_speeds() {
    let (length, radius, mass, inertia) = (0.3_f64, 0.015, 10.0, [0.1125, 0.05652]);
    let profile = BeamProfile::Circle { radius };
    let p = profile.properties(POISSON);
    let ei = STEEL * p.iy;
    let top = rpm(12_000.0);

    let slender = [12.0 * ei / length.powi(3), 6.0 * ei / length.powi(2), 4.0 * ei / length];
    let at_rest = roots(|w| overhung(slender, mass, inertia, w, 0.0), 1.0, 5000.0);
    close(at_rest[0] / TAU, 45.257, 1e-4, "slender, at rest");
    close(at_rest[1] / TAU, 239.262, 1e-4, "slender, at rest");
    close(roots(|w| overhung(slender, mass, inertia, w, -top), 1.0, 5000.0)[0] / TAU, 23.850, 1e-4, "slender, backward");
    close(roots(|w| overhung(slender, mass, inertia, w, top), 1.0, 5000.0)[0] / TAU, 67.265, 1e-4, "slender, forward");
    // Synchronous whirl: ω = Ω.
    let synchronous = |k: [f64; 3], sense: f64| roots(|w| overhung(k, mass, inertia, w, sense * w), 1.0, top);
    let slender_critical = [synchronous(slender, -1.0)[0], synchronous(slender, 1.0)[0], synchronous(slender, -1.0)[1]];
    for (got, want) in slender_critical.iter().zip([2401.0, 3123.0, 9388.0]) {
        close(got * 60.0 / TAU, want, 3e-4, "slender, critical");
    }

    // The end's flexibility with shear, inverted.
    let gas = STEEL / (2.0 * (1.0 + POISSON)) * p.shear_y;
    let (f11, f12, f22) = (length.powi(3) / (3.0 * ei) + length / gas, length.powi(2) / (2.0 * ei), length / ei);
    let det = f11 * f22 - f12 * f12;
    let k = [f22 / det, f12 / det, f11 / det];

    // The shaft's mass is 2e-5 of the disk's. Its end does not twist: a twisting mode at 69 Hz would
    // meet the 1× line too.
    let mut m = model(1.0);
    shaft(&mut m, 4, length, profile);
    hold(&mut m, "clamp", 1, [HELD; 6]);
    hold(&mut m, "untwisted", 5, [FREE, FREE, FREE, HELD, FREE, FREE]);
    disk(&mut m, 5, mass, inertia);
    let speeds: Vec<f64> = (0..=24).map(|i| top * f64::from(i) / 24.0).collect();
    let i = RotorInput { operating: Some([rpm(4000.0), rpm(6000.0)]), nodes: vec![1, 5], basis: Some(5), ..input(speeds, 5) };
    let r = run(&m, &i);
    for (whirl, sense) in [(Whirl::Forward, 1.0), (Whirl::Backward, -1.0)] {
        let want = roots(|w| overhung(k, mass, inertia, w, sense * top), 1.0, 20_000.0);
        assert_eq!(want.len(), 2);
        for (skip, w) in want.iter().enumerate() {
            close(whirling(&r, 24, whirl, skip), *w, 1e-5, "at 12 000 rpm");
        }
    }
    let want = [(synchronous(k, -1.0)[0], Whirl::Backward), (synchronous(k, 1.0)[0], Whirl::Forward), (synchronous(k, -1.0)[1], Whirl::Backward)];
    assert_eq!(r.critical.len(), 3, "{:?}", r.critical);
    for (got, (speed, whirl)) in r.critical.iter().zip(want) {
        close(got.speed, speed, 1e-5, "critical speed");
        close(got.frequency * TAU, got.speed, 1e-8, "it is synchronous");
        assert_eq!((got.whirl, got.order), (whirl, 1.0));
        let margin = got.margin.unwrap();
        let (low, high) = (rpm(4000.0), rpm(6000.0));
        close(margin, if speed < low { 1.0 - speed / low } else { speed / high - 1.0 }, 1e-4, "the margin");
    }
    // The clamp stays, and the disk's node circles: with the spin or against it.
    for point in r.curves.iter().filter_map(|c| c.points[24].as_ref()) {
        let [clamp, end] = point.orbits[..] else { panic!("{:?}", point.orbits) };
        assert_eq!((clamp.node, end.node, clamp.major), (1, 5, 0.0));
        match point.whirl {
            Some(Whirl::Forward) => close(end.minor, end.major, 1e-6, "a circle"),
            Some(Whirl::Backward) => close(-end.minor, end.major, 1e-6, "a circle"),
            _ => {}
        }
    }
    // The speeds asked for do not move the critical speeds.
    let few = run(&m, &RotorInput { speeds: vec![0.0, rpm(2700.0), top], ..i });
    assert_eq!(few.critical.len(), 3, "{:?}", few.critical);
    for (a, b) in few.critical.iter().zip(&r.critical) {
        close(a.speed, b.speed, 1e-7, "with three speeds");
    }
}

/// A disk on springs and dashpots that turn only, its node on a hair of a shaft that gives it
/// rotations and no stiffness to speak of (4 E I / L is 10⁻¹¹ k): I_d θ̈ + (c ∓ i I_p Ω) θ̇ + k θ = 0, whose
/// roots are s = [−b ± √(b² − 4 I_d k)] / 2 I_d, b = c ∓ i I_p Ω.
#[test]
fn a_disk_on_damped_springs_follows_its_complex_roots() {
    let ([polar, across], k, c, speed) = ([0.2_f64, 0.12_f64], 5e4_f64, 6.0_f64, 400.0_f64);
    let mut m = model(1.0);
    shaft(&mut m, 1, 0.01, BeamProfile::Circle { radius: 1e-5 });
    hold(&mut m, "far", 2, [HELD; 6]);
    disk(&mut m, 1, 1.0, [polar, across]);
    hold(&mut m, "centre", 1, [HELD, HELD, HELD, HELD, FREE, FREE]);
    let at = || Target::Set("disk".into());
    for dof in [5, 6] {
        m.add_spring(&format!("k{dof}"), Spring::Spring { first: at(), second: None, direction: Direction::Dof(dof), stiffness: k }).unwrap();
        m.add_spring(&format!("c{dof}"), Spring::Dashpot { first: at(), second: None, direction: Direction::Dof(dof), coefficient: c }).unwrap();
    }
    let r = run(&m, &input(vec![0.0, speed], 2));
    assert_eq!(r.curves.len(), 2);
    for (whirl, sense) in [(Whirl::Forward, 1.0), (Whirl::Backward, -1.0)] {
        // The root with a positive frequency, by Newton's method on the complex quadratic.
        let b = [c, -sense * polar * speed];
        let mut s = [-0.5 * c / across, (k / across).sqrt()];
        for _ in 0..50 {
            let [x, y] = s;
            let f = [across * (x * x - y * y) + b[0] * x - b[1] * y + k, 2.0 * across * x * y + b[0] * y + b[1] * x];
            let d = [2.0 * across * x + b[0], 2.0 * across * y + b[1]];
            let n = d[0] * d[0] + d[1] * d[1];
            s = [x - (f[0] * d[0] + f[1] * d[1]) / n, y - (f[1] * d[0] - f[0] * d[1]) / n];
        }
        let found: Vec<&RotorPoint> = r.curves.iter().filter_map(|c| c.points[1].as_ref()).filter(|p| p.whirl == Some(whirl)).collect();
        assert_eq!(found.len(), 1, "{whirl:?}");
        close(found[0].frequency * TAU, s[1], 1e-9, "frequency");
        close(found[0].damping, -s[0] / (s[0] * s[0] + s[1] * s[1]).sqrt(), 1e-9, "damping");
        assert!(!found[0].unstable);
    }
}

/// Dashpots that hold both tilts at rest from oscillating let them when the disk spins: where that begins is
/// between the speeds given, and is said not to be searched.
#[test]
fn a_mode_that_starts_to_oscillate_between_two_speeds_is_warned_about() {
    let mut m = model(1.0);
    shaft(&mut m, 1, 0.01, BeamProfile::Circle { radius: 1e-5 });
    hold(&mut m, "far", 2, [HELD; 6]);
    disk(&mut m, 1, 1.0, [0.9, 1.0]);
    hold(&mut m, "centre", 1, [HELD, HELD, HELD, HELD, FREE, FREE]);
    let at = || Target::Set("disk".into());
    for dof in [5, 6] {
        m.add_spring(&format!("k{dof}"), Spring::Spring { first: at(), second: None, direction: Direction::Dof(dof), stiffness: 1.0 }).unwrap();
        m.add_spring(&format!("c{dof}"), Spring::Dashpot { first: at(), second: None, direction: Direction::Dof(dof), coefficient: 3.0 }).unwrap();
    }
    // c² > 4 I k: overdamped at rest.
    let r = run(&m, &input(vec![0.0, 10.0], 2));
    assert!(r.warnings.iter().any(|w| w.contains("starts or stops oscillating")), "{:?}", r.warnings);
}

/// What cannot spin, or would make the equations periodic, is refused by name.
#[test]
fn what_cannot_spin_is_refused() {
    let refusal = |m: &Model, i: &RotorInput| solve_rotor(m, None, i, &Limits::default()).unwrap_err().to_string();
    let good = input(vec![0.0, 100.0], 2);
    let mut m = model(7850.0);
    shaft(&mut m, 2, 1.0, BeamProfile::Rectangle { width: 0.02, height: 0.04 });
    hold(&mut m, "clamp", 1, [HELD; 6]);
    assert!(refusal(&m, &good).contains("must be round"), "{}", refusal(&m, &good));

    let mut m = model(7850.0);
    shaft(&mut m, 2, 1.0, BeamProfile::Circle { radius: 0.02 });
    hold(&mut m, "clamp", 1, [HELD; 6]);
    for (bad, words) in [
        (RotorInput { rotating: "nope".into(), ..good.clone() }, "`nope` does not exist"),
        (RotorInput { direction: [0.0, 1.0, 0.0], ..good.clone() }, "off the axis"),
        (RotorInput { direction: [0.0; 3], ..good.clone() }, "direction"),
        (RotorInput { direction: [f64::NAN, 0.0, 0.0], ..good.clone() }, "direction"),
        (RotorInput { speeds: Vec::new(), ..good.clone() }, "speeds"),
        (RotorInput { speeds: vec![1.0, 1.0], ..good.clone() }, "rising"),
        (RotorInput { speeds: vec![-1.0, 1.0], ..good.clone() }, "rising"),
        (RotorInput { speeds: vec![f64::INFINITY], ..good.clone() }, "rising"),
        (RotorInput { modes: 0, ..good.clone() }, "modes"),
        (RotorInput { basis: Some(1), ..good.clone() }, "reduction"),
        (RotorInput { orders: vec![0.0], ..good.clone() }, "orders"),
        (RotorInput { nodes: vec![99], ..good.clone() }, "node 99"),
        (RotorInput { operating: Some([2.0, 1.0]), ..good.clone() }, "operating"),
    ] {
        let e = refusal(&m, &bad);
        assert!(e.contains(words), "{words}: {e}");
    }
    let (a, b) = (Target::Set("clamp".into()), Target::Set("tip".into()));
    m.add_set("tip", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_spring("inner", Spring::Dashpot { first: a, second: Some(b), direction: Direction::Dof(2), coefficient: 1.0 }).unwrap();
    assert!(refusal(&m, &good).contains("dashpot `inner`"));
    m.remove_spring("inner").unwrap();
    let target = Target::Set("tip".into());
    m.add_mass("blade", PointMass { target, mass: Some(Mass::Isotropic(1.0)), inertia: Some([3.0, 1.0, 2.0, 0.0, 0.0, 0.0]) }).unwrap();
    assert!(refusal(&m, &good).contains("point mass `blade`"));
}
