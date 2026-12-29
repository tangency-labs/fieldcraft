//! A step that continues from another (`continues_from`):
//! - split at an increment's end, two steps are the uninterrupted run (an invariant of the
//!   central-difference scheme: vⁿ = v^{n−½} + ½Δt aⁿ and v^{n+½} = vⁿ + ½Δt aⁿ), with a
//!   rate-dependent plastic material, whose stress stands above its static yield, and with
//!   friction contact;
//! - damage goes on from where it was: with a constant fracture strain of 0.2 (G. R. Johnson,
//!   W. H. Cook, *Eng. Fract. Mech.* 21:31–48, 1985), a plastic strain of 0.12 leaves D = 0.6 and
//!   the element fails after 0.08 more; it stays failed.

use fieldcraft_explicit::{ExplicitResult, Limits, solve_explicit, solve_explicit_chain};
use fieldcraft_model::*;

/// A box of one-point hex8 added to the model; its elements.
fn block(m: &mut Model, origin: [f64; 3], size: [f64; 3], n: [usize; 3]) -> Vec<u32> {
    let base = m.nodes().keys().next_back().map_or(1, |l| l + 1);
    let at = |i: usize, j: usize, k: usize| base + (i + (n[0] + 1) * (j + (n[1] + 1) * k)) as u32;
    for k in 0..=n[2] {
        for j in 0..=n[1] {
            for i in 0..=n[0] {
                m.set_node(at(i, j, k), [0, 1, 2].map(|d| origin[d] + size[d] * [i, j, k][d] as f64 / n[d] as f64)).unwrap();
            }
        }
    }
    let first = m.elements().keys().next_back().map_or(1, |l| l + 1);
    let mut out = Vec::new();
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let square = |k: usize| [at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k)];
                let label = first + out.len() as u32;
                m.set_element(label, ElementKind::Hex8, square(k).into_iter().chain(square(k + 1)).collect()).unwrap();
                out.push(label);
            }
        }
    }
    out
}

/// A section of `material` on `elements`, under the set `name`.
fn section(m: &mut Model, name: &str, elements: &[u32], material: Material) {
    m.add_set(name, Set { elements: elements.to_vec(), ..Set::default() }).unwrap();
    m.add_material(name, material).unwrap();
    let formulation = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    m.add_section(name, Section { set: name.into(), material: name.into(), kind: SectionKind::Solid {}, formulation, reference_point: None })
        .unwrap();
}

/// The set `name` of the nodes at `at` along `axis`.
fn plane(m: &mut Model, name: &str, axis: usize, at: f64) {
    let nodes = m.nodes().iter().filter(|(_, n)| (n.xyz[axis] - at).abs() < 1e-9).map(|(l, _)| *l).collect();
    m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
}

/// Elastic, with a density.
fn elastic(young: f64, poisson: f64, density: f64) -> Material {
    Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() }
}

/// Add an explicit step with its boundary conditions and loads.
fn step(m: &mut Model, name: &str, settings: ExplicitDynamic, bcs: &[&str], loads: &[&str]) {
    let mut s = Step::new(name, Procedure::ExplicitDynamic(settings));
    s.boundary_conditions = bcs.iter().map(|b| b.to_string()).collect();
    s.loads = loads.iter().map(|l| l.to_string()).collect();
    m.add_step(s, None).unwrap();
}

/// A step whose increment is constant (no bulk viscosity, the undeformed mesh's gradients), so
/// that a run can be split at the end of an increment.
fn steady(end: f64) -> ExplicitDynamic {
    ExplicitDynamic { bulk_viscosity: BulkViscosity { linear: 0.0, quadratic: 0.0 }, nonlinear_geometry: false, ..ExplicitDynamic::new(end) }
}

fn assert_near(what: &str, a: &[f64], b: &[f64]) {
    let size = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    assert!(size > 0.0 && a.len() == b.len(), "{what}: {size}, {} and {}", a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert!((x - y).abs() <= 1e-8 * size, "{what}: {x} vs {y} (largest {size})");
    }
}

/// Solve `settings` in one step and in two, split at the first increment from the `from`th that
/// `split` takes, and check that they end the same; the two steps' results.
fn split_run(
    m: &mut Model,
    settings: ExplicitDynamic,
    bcs: &[&str],
    loads: &[&str],
    from: usize,
    split: impl Fn(&ExplicitResult, usize) -> bool,
) -> [ExplicitResult; 2] {
    step(m, "Whole", settings.clone(), bcs, loads);
    let whole = solve_explicit(m, Some("Whole"), &Limits::default()).unwrap();
    assert!(!whole.end_state.is_kept(), "no step continues from it");
    // The history interval is shorter than an increment: every increment has a sample.
    assert_eq!(whole.history.time.len() as u64, whole.increments + 1);
    let k = (from..whole.history.time.len()).find(|k| split(&whole, *k)).unwrap();
    let at = whole.history.time[k];
    step(m, "First", ExplicitDynamic { end_time: at, ..settings.clone() }, bcs, loads);
    let rest = ExplicitDynamic {
        end_time: settings.end_time - at,
        continues_from: Some("First".into()),
        initial_velocities: Vec::new(),
        ..settings.clone()
    };
    step(m, "Second", rest, bcs, loads);
    let chain = solve_explicit_chain(m, Some("Second"), &Limits::default(), None).unwrap();
    let [first, second]: [ExplicitResult; 2] = chain.try_into().unwrap();
    assert_eq!((first.step.as_str(), second.step.as_str()), ("First", "Second"));
    assert!(first.end_state.is_kept() && !second.end_state.is_kept());
    assert_eq!(first.increments, k as u64);
    assert_eq!(first.increments + second.increments, whole.increments);
    assert_eq!((second.frames[0].time, second.history.time[0]), (0.0, 0.0));

    let (a, b) = (second.frames.last().unwrap(), whole.frames.last().unwrap());
    assert_near("displacement", a.displacement.as_flattened(), b.displacement.as_flattened());
    assert_near("velocity", a.velocity.as_flattened(), b.velocity.as_flattened());
    assert_near("stress", a.stress.as_flattened(), b.stress.as_flattened());
    // The energies are each step's own, and add up.
    assert_near("kinetic at the split", &[second.initial_kinetic], &[first.energy.kinetic]);
    let sum = |f: fn(&fieldcraft_explicit::Energies) -> f64| (f(&first.energy) + f(&second.energy), f(&whole.energy));
    let sums = [sum(|e| e.internal), sum(|e| e.external), sum(|e| e.friction), sum(|e| e.plastic), sum(|e| e.contact)];
    let (parts, all): (Vec<f64>, Vec<f64>) = sums.into_iter().unzip();
    assert_near("energies", &parts, &all);
    // Continuing from the kept result is the same solve.
    let again = solve_explicit_chain(m, Some("Second"), &Limits::default(), Some(&first)).unwrap();
    assert!(again.len() == 1 && again[0] == second);
    [first, second]
}

/// A Johnson–Cook bar pulled past yield: its stress stands above the static yield by the rate
/// term, which a point updated over no time would lose.
#[test]
fn a_rate_dependent_plastic_bar_split_in_two_is_one_run() {
    let mut m = Model::default();
    let all = block(&mut m, [0.0; 3], [4.0, 0.5, 0.5], [8, 1, 1]);
    let plastic = Plastic::JohnsonCook {
        a: 10.0,
        b: 50.0,
        n: 0.5,
        c: 0.05,
        m: 1.0,
        reference_strain_rate: 1e-3,
        room_temperature: 293.0,
        melt_temperature: 1793.0,
        specific_heat: None,
        taylor_quinney: 0.9,
    };
    section(&mut m, "bar", &all, Material { plastic: Some(plastic), ..elastic(1.0e4, 0.3, 1.0) });
    plane(&mut m, "root", 0, 0.0);
    plane(&mut m, "tip", 0, 4.0);
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    let pull = Load::Force { target: Target::Set("tip".into()), vector: [6.0, 0.0, 0.0], distribution: Distribution::Total };
    m.add_load("pull", pull).unwrap();
    let [first, second] = split_run(&mut m, steady(0.2), &["hold"], &["pull"], 20, |_, _| true);
    let plastic = |r: &ExplicitResult, frame: usize| r.frames[frame].plastic_strain.iter().copied().fold(0.0, f64::max);
    let split = plastic(&first, first.frames.len() - 1);
    assert!(split > 0.0 && plastic(&second, 0) == split, "the plastic strain is carried: {split}");
    assert_eq!(first.frames.last().unwrap().stress, second.frames[0].stress);
}

/// A block launched along a plate under gravity, split while it is pressed on it: the friction
/// goes on.
#[test]
fn a_sliding_block_split_in_two_is_one_run() {
    let mut m = Model::default();
    let block_elements = block(&mut m, [0.0; 3], [1.0, 1.0, 0.5], [3, 3, 2]);
    let plate = block(&mut m, [-0.5, -0.5, -0.5], [2.5, 2.0, 0.5], [5, 4, 1]);
    section(&mut m, "block", &block_elements, elastic(1.0e5, 0.3, 1.0));
    section(&mut m, "plate", &plate, elastic(1.0e5, 0.3, 1.0));
    plane(&mut m, "base", 2, -0.5);
    let facing = |m: &Model, elements: &[u32]| -> Vec<ElementFace> {
        let flat = |e: u32, local: &[usize]| {
            let nodes = &m.element(e).unwrap().nodes;
            local.iter().all(|n| m.node(nodes[*n]).unwrap().xyz[2].abs() < 1e-9)
        };
        let faces = ElementKind::Hex8.faces();
        elements
            .iter()
            .flat_map(|&e| faces.iter().enumerate().filter(move |(_, l)| flat(e, l)).map(move |(f, _)| ElementFace { element: e, face: f as u8 + 1 }))
            .collect()
    };
    let (top, under) = (facing(&m, &plate), facing(&m, &block_elements));
    m.add_set("top", Set { faces: top, ..Set::default() }).unwrap();
    m.add_set("under", Set { faces: under, ..Set::default() }).unwrap();
    let pair = ContactSurfaces::Pair { main: "top".into(), secondary: "under".into() };
    m.add_contact("slide", Contact { friction: Friction::coulomb(0.3), ..Contact::new(pair) }).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_load("weight", Load::Gravity { acceleration: [0.0, 0.0, -10.0], set: Some("block".into()) }).unwrap();
    let launched = ExplicitDynamic { initial_velocities: vec![InitialVelocity { set: "block".into(), velocity: [3.0, 0.0, 0.0] }], ..steady(0.05) };
    let pressed = |r: &ExplicitResult, k: usize| r.history.contact_force[k][0] > 0.0;
    let [first, second] = split_run(&mut m, launched, &["hold"], &["weight"], 30, pressed);
    assert_eq!(first.history.contact_force.last(), second.history.contact_force.first());
    assert!(first.energy.friction > 0.0 && second.energy.friction > 0.0);
}

/// A unit cube that fails at a plastic strain of 0.2, and for each of two events the boundary conditions that pull it by an
/// axial strain. Every node is moved, without a change of volume, so that its equivalent plastic strain is the
/// axial strain less the yield strain σ_y / 3G.
fn pulled_cube(young: f64, poisson: f64, plastic: Plastic, strains: [f64; 2]) -> (Model, Vec<Vec<String>>) {
    let mut m = Model::default();
    let cube = block(&mut m, [0.0; 3], [1.0; 3], [1, 1, 1]);
    let material = Material {
        plastic: Some(plastic),
        damage: Some(Damage::JohnsonCook { d1: 0.2, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 }),
        ..elastic(young, poisson, 7.8e-9)
    };
    section(&mut m, "cube", &cube, material);
    let mut names: Vec<Vec<String>> = Vec::new();
    for (axis, share) in [1.0, -0.5, -0.5].into_iter().enumerate() {
        let only = |v: f64| {
            let mut values = [None; 6];
            values[axis] = Some(v);
            values
        };
        plane(&mut m, &format!("low{axis}"), axis, 0.0);
        plane(&mut m, &format!("high{axis}"), axis, 1.0);
        for (event, strain) in strains.into_iter().enumerate() {
            let low = BoundaryCondition::Displacement { target: Target::Set(format!("low{axis}")), values: only(0.0) };
            let high = BoundaryCondition::Displacement { target: Target::Set(format!("high{axis}")), values: only(share * strain) };
            names.resize(2, Vec::new());
            for (side, bc) in [("low", low), ("high", high)] {
                let name = format!("{side}{axis}-{event}");
                m.add_boundary_condition(&name, bc).unwrap();
                names[event].push(name);
            }
        }
    }
    (m, names)
}

/// Two pulls of the cube, the second of which breaks it.
#[test]
fn damage_goes_on_in_the_second_event_and_failure_stays() {
    let (young, poisson, yield_stress) = (200_000.0, 0.3, 250.0);
    let first_yield = yield_stress / (1.5 * young / (1.0 + poisson));
    let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
    let (mut m, names) = pulled_cube(young, poisson, plastic, [0.12 + first_yield, 0.10]);
    let end = 1e-4;
    for (k, name) in ["First", "Second", "Third"].into_iter().enumerate() {
        let before = [None, Some("First"), Some("Second")][k];
        let settings = ExplicitDynamic { continues_from: before.map(Into::into), ..steady(end) };
        let bcs: Vec<&str> = names[k.min(1)].iter().map(String::as_str).collect();
        step(&mut m, name, settings, &bcs, &[]);
    }
    let runs = solve_explicit_chain(&m, Some("Third"), &Limits::default(), None).unwrap();
    let [first, second, third]: [ExplicitResult; 3] = runs.try_into().unwrap();
    let after = first.frames.last().unwrap();
    assert!((after.plastic_strain[0] - 0.12).abs() < 1e-9 && (after.damage[0] - 0.6).abs() < 1e-8, "{after:?}");
    assert_eq!((second.frames[0].damage[0], second.frames[0].failed[0]), (after.damage[0], false));
    // What a step started with is kept apart from its frames.
    let started = second.end_state.started().unwrap();
    assert_eq!((started.failed, started.damage, started.plastic_strain), (0, Some(after.damage[0]), Some(after.plastic_strain[0])));
    assert_eq!(third.end_state.started().map(|s| s.failed), Some(1));
    // 0.08 of the second event's 0.10.
    assert_eq!(second.eroded.len(), 1);
    let failed = second.eroded[0].time;
    assert!(failed > 0.8 * end - 1e-6 * end && failed < 0.8 * end + 1.01 * second.initial_increment, "{failed}");
    // The energy account is the second event's: σ_y times its plastic strain on a unit volume.
    let plastic = yield_stress * 0.1 * failed / end;
    assert!((second.energy.plastic - plastic).abs() < 1e-6 * plastic, "{} vs {plastic}", second.energy.plastic);
    assert!(third.eroded.is_empty() && third.frames.iter().all(|f| f.failed[0]));
    assert_eq!(third.energy.internal, 0.0);
}

/// The increment a continued step starts with is that of the elements it has. A fast pull leaves the cube just short of its
/// failure, at a stress σ_y (1 + C ln ε̇/ε̇₀) that would flow on to it at no strain rate; without the cube the
/// step would have no bound but its end.
#[test]
fn a_continued_step_s_first_increment_breaks_nothing() {
    let (young, poisson, yield_stress, rate_term, end) = (200_000.0, 0.3, 250.0, 0.05, 1e-4);
    let stiffness = 1.5 * young / (1.0 + poisson);
    let plastic = Plastic::JohnsonCook {
        a: yield_stress,
        b: 0.0,
        n: 1.0,
        c: rate_term,
        m: 1.0,
        reference_strain_rate: 1.0,
        room_temperature: 293.0,
        melt_temperature: 1793.0,
        specific_heat: None,
        taylor_quinney: 0.9,
    };
    // The strain the stress above the static yield would flow by, and a plastic strain half of it short of 0.2.
    let over = yield_stress * rate_term * libm::log(0.2 / end);
    let short = 0.5 * over / stiffness;
    let strain = 0.2 - short + (yield_stress + over) / stiffness;
    let (mut m, names) = pulled_cube(young, poisson, plastic, [strain, 0.10]);
    for (k, name) in ["First", "Second"].into_iter().enumerate() {
        let settings = ExplicitDynamic { continues_from: (k == 1).then(|| "First".into()), ..steady(end) };
        let bcs: Vec<&str> = names[k].iter().map(String::as_str).collect();
        step(&mut m, name, settings, &bcs, &[]);
    }
    let runs = solve_explicit_chain(&m, Some("Second"), &Limits::default(), None).unwrap();
    let [first, second]: [ExplicitResult; 2] = runs.try_into().unwrap();
    let after = first.frames.last().unwrap();
    assert!(!after.failed[0] && after.damage[0] > 1.0 - 1.5 * short / 0.2, "{after:?}");
    assert!(first.initial_increment < 0.1 * end, "{}", first.initial_increment);
    assert!(
        (second.initial_increment / first.initial_increment - 1.0).abs() < 1e-9,
        "{} after {}",
        second.initial_increment,
        first.initial_increment
    );
    assert!(!second.frames[0].failed[0] && second.eroded.len() == 1, "it breaks in the step, not before it");
}

/// A cube that dashpots slow down stays where the next step stops it: what damped its old velocity does not push it back.
#[test]
fn a_velocity_given_to_a_continued_step_is_damped_as_itself() {
    let mut m = Model::default();
    let all = block(&mut m, [0.0; 3], [1.0; 3], [1, 1, 1]);
    section(&mut m, "cube", &all, elastic(1.0e4, 0.3, 1.0));
    m.add_set("nodes", Set { nodes: m.nodes().keys().copied().collect(), ..Set::default() }).unwrap();
    m.add_spring("air", Spring::Dashpot { first: Target::Set("nodes".into()), second: None, direction: Direction::Dof(1), coefficient: 0.1 })
        .unwrap();
    let moving = |x: f64| vec![InitialVelocity { set: "nodes".into(), velocity: [x, 0.0, 0.0] }];
    step(&mut m, "First", ExplicitDynamic { initial_velocities: moving(1.0), ..steady(0.5) }, &[], &[]);
    step(&mut m, "Second", ExplicitDynamic { initial_velocities: moving(0.0), continues_from: Some("First".into()), ..steady(0.5) }, &[], &[]);
    let runs = solve_explicit_chain(&m, Some("Second"), &Limits::default(), None).unwrap();
    let [first, second]: [ExplicitResult; 2] = runs.try_into().unwrap();
    let (before, after) = (first.frames.last().unwrap(), second.frames.last().unwrap());
    // ẍ = −(c/m) ẋ with c/m = 0.8 from a speed of 1; the damping lags by half an increment.
    assert!((before.velocity[0][0] / libm::exp(-0.4) - 1.0).abs() < 1e-2, "{:?}", before.velocity[0]);
    for (a, b) in after.displacement.iter().zip(&before.displacement) {
        assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-9), "{a:?} after {b:?}");
    }
}

/// Temperature loads would strain the body again from the start of the second step.
#[test]
fn temperature_loads_in_a_chain_are_refused() {
    let mut m = Model::default();
    let all = block(&mut m, [0.0; 3], [1.0; 3], [1, 1, 1]);
    section(&mut m, "cube", &all, elastic(1.0e4, 0.3, 1.0));
    m.add_load("warm", Load::Temperature { target: Target::Set("cube".into()), value: 300.0 }).unwrap();
    step(&mut m, "First", steady(0.01), &[], &["warm"]);
    step(&mut m, "Second", ExplicitDynamic { continues_from: Some("First".into()), ..steady(0.01) }, &[], &[]);
    let e = solve_explicit(&m, Some("Second"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("temperature loads in step `First`"), "{e}");
}
