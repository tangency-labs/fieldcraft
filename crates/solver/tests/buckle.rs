//! Linear buckling against closed forms: Euler columns of hex20 solids (pinned–pinned by a
//! symmetry plane at midspan, and clamped–free), with Engesser's shear correction
//! P = P_e / (1 + P_e/(κ G A)) (S. P. Timoshenko, J. M. Gere, *Theory of Elastic Stability*,
//! 2nd ed., McGraw-Hill 1961, §2.1, §2.17), the shifted (LDLᵀ) form against the plain one, and
//! what buckling steps refuse.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, Location, StepResult, solve_buckle};

const E: f64 = 1000.0;
const B: f64 = 1.0;
const L: f64 = 20.0;

fn buckle(modes: u32, shift: Option<f64>) -> Procedure {
    Procedure::Buckle { modes, shift }
}

/// Engesser's critical load of a square column of side B and effective length `le`, ν = 0.
fn engesser(le: f64) -> f64 {
    let (a, i, g) = (B * B, B.powi(4) / 12.0, E / 2.0);
    let pe = std::f64::consts::PI.powi(2) * E * i / (le * le);
    pe / (1.0 + pe / (5.0 / 6.0 * g * a))
}

/// A column of `length` along z, 2 × 2 × `cells` hex20, pressed by a unit pressure on its top.
fn column(length: f64, cells: usize, shift: Option<f64>) -> Grid {
    let mut g = grid([2, 2, cells], ElementKind::Hex20, |x| [B * x[0], B * x[1], length * x[2]]);
    g.define(iso(E, 0.0), None, Formulation::default(), buckle(3, shift));
    g.face_set("top", |x| near(x[2], 1.0));
    g.load("press", Load::Pressure { set: "top".into(), magnitude: 1.0 });
    g
}

#[test]
fn euler_columns() {
    // Pinned–pinned: half the column, the pinned end (z = 0 here is the loaded top) held
    // laterally over its face (which leaves its rotation free), midspan a symmetry plane.
    let mut g = grid([2, 2, 10], ElementKind::Hex20, |x| [B * x[0], B * x[1], L / 2.0 * x[2]]);
    g.define(iso(E, 0.0), None, Formulation::default(), buckle(2, None));
    g.face_set("end", |x| near(x[2], 0.0));
    g.load("press", Load::Pressure { set: "end".into(), magnitude: 1.0 });
    g.node_set("pin", |x| near(x[2], 0.0));
    g.bc("pin", BoundaryCondition::Displacement { target: Target::Set("pin".into()), values: [Some(0.0), Some(0.0), None, None, None, None] });
    g.symmetry("mid", Symmetry::Z, |x| near(x[2], 1.0));
    let r = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap();
    let want = engesser(L) / (B * B);
    let got = r.modes[0].eigenvalue;
    eprintln!("pinned: λ = {got:.6} (Engesser {want:.6}, {:+.3} %), second {:.6}", 100.0 * (got / want - 1.0), r.modes[1].eigenvalue);
    assert!((got / want - 1.0).abs() < 5e-3);
    assert!((r.modes[1].eigenvalue / got - 1.0).abs() < 1e-6, "the square section's two planes");
    assert!(r.found.negative.is_empty() || r.found.negative[0] < -got);

    // Clamped–free: the base held, the top free: le = 2L.
    let mut g = column(L / 2.0, 10, None);
    g.fixed("base", |x| near(x[2], 0.0));
    let r = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap();
    let want = engesser(L) / (B * B);
    let got = r.modes[0].eigenvalue;
    eprintln!("clamped–free: λ = {got:.6} (Engesser {want:.6}, {:+.3} %)", 100.0 * (got / want - 1.0));
    assert!((got / want - 1.0).abs() < 5e-3);
    // Scaled to a largest translation of 1, which is lateral at the free top.
    let big = r.modes[0].shape.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!((big - 1.0).abs() < 1e-12);

    // Shifted between the first and the higher modes (LDLᵀ of K + σ K_σ): its inertia counts
    // the two load factors below the shift, and the modes above it come out.
    let mut s = column(L / 2.0, 10, Some(2.0 * got));
    s.fixed("base", |x| near(x[2], 0.0));
    let shifted = solve_buckle(&s.model, Some("Step"), &Limits::default()).unwrap();
    let info = &shifted.found;
    assert_eq!(info.below_shift, Some(2));
    let third = r.modes[2].eigenvalue;
    assert!((shifted.modes[0].eigenvalue / third - 1.0).abs() < 1e-7, "{} vs {third}", shifted.modes[0].eigenvalue);
}

/// A pinned strut buckles in one half wave over its length: with three linear elements along it, or
/// one quadratic, the mesh is said to be too coarse; with four, or two, it is not.
#[test]
fn a_mesh_too_coarse_for_the_buckling_wave_is_said() {
    let said = |kind: ElementKind, cells: usize| {
        let mut g = grid([1, 1, cells], kind, |x| [B * x[0], B * x[1], L * x[2]]);
        g.define(iso(E, 0.0), None, Formulation::default(), buckle(1, None));
        for (name, end) in [("low", 0.0), ("high", 1.0)] {
            g.face_set(name, |x| near(x[2], end));
            g.load(name, Load::Pressure { set: name.into(), magnitude: 1.0 });
        }
        // The ends held sideways and free to turn; one node takes up the motion along the strut.
        g.node_set("pins", |x| near(x[2], 0.0) || near(x[2], 1.0));
        g.bc("pins", BoundaryCondition::Displacement { target: Target::Set("pins".into()), values: [Some(0.0), Some(0.0), None, None, None, None] });
        g.node_set("one", |x| near(x[0], 0.0) && near(x[1], 0.0) && near(x[2], 0.0));
        g.bc("one", BoundaryCondition::Displacement { target: Target::Set("one".into()), values: [None, None, Some(0.0), None, None, None] });
        let r = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap();
        r.warnings.iter().any(|w| w.contains("too short for the mesh"))
    };
    assert!(said(ElementKind::Hex8, 3) && !said(ElementKind::Hex8, 4) && !said(ElementKind::Hex8, 9));
    assert!(said(ElementKind::Hex20, 1) && !said(ElementKind::Hex20, 2) && !said(ElementKind::Hex20, 5));
}

/// A drum pressed from outside dents in some ten waves round it: with 36 shells round, under two in a half wave, that is
/// said, though the neighbours of a node lie on a curve; with 120 it is not.
#[test]
fn a_coarse_wave_round_a_drum_is_said() {
    let said = |round: u32, along: u32| {
        let mut m = Model::default();
        let node = |i: u32, k: u32| 1 + (i % round) + round * k;
        for k in 0..=along {
            for i in 0..round {
                let a = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(round);
                m.set_node(node(i, k), [a.cos(), a.sin(), f64::from(k) / f64::from(along)]).unwrap();
            }
        }
        for k in 0..along {
            for i in 0..round {
                m.set_element(1 + i + round * k, ElementKind::Quad4, vec![node(i, k), node(i + 1, k), node(i + 1, k + 1), node(i, k + 1)]).unwrap();
            }
        }
        let elements: Vec<u32> = (1..=round * along).collect();
        let faces = elements.iter().map(|e| ElementFace { element: *e, face: 1 }).collect();
        m.add_set("all", Set { elements, ..Set::default() }).unwrap();
        m.add_set("outside", Set { faces, ..Set::default() }).unwrap();
        m.add_set("rims", Set { nodes: (0..round).flat_map(|i| [node(i, 0), node(i, along)]).collect(), ..Set::default() }).unwrap();
        m.add_set("one", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_material("Mat", Material { elastic: Some(iso(E, 0.3)), ..Material::default() }).unwrap();
        let kind = SectionKind::Shell { thickness: 0.005, offset: 0.0, points: 3 };
        m.add_section(
            "wall",
            Section { set: "all".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        m.add_step(Step::new("Step", buckle(1, None)), None).unwrap();
        m.add_load("press", Load::Pressure { set: "outside".into(), magnitude: 1.0 }).unwrap();
        m.set_load_active("Step", "press", true).unwrap();
        for (set, values) in [("rims", [Some(0.0), Some(0.0), None, None, None, None]), ("one", [None, None, Some(0.0), None, None, None])] {
            m.add_boundary_condition(set, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
            m.set_boundary_condition_active("Step", set, true).unwrap();
        }
        let r = solve_buckle(&m, Some("Step"), &Limits::default()).unwrap();
        r.warnings.iter().any(|w| w.contains("too short for the mesh"))
    };
    assert!(said(36, 8) && !said(120, 16));
}

/// A cross of four thin plates, pressed from both ends, twists: with one shell across each arm its section still turns
/// as it is, so only the elements along it are judged.
#[test]
fn a_section_that_turns_is_no_short_wave() {
    let said = |along: u32| {
        let (arm, thickness, length) = (1.0, 0.05, 10.0);
        let mut m = Model::default();
        let level = |k: u32| 5 * k + 1;
        for k in 0..=along {
            let z = length * f64::from(k) / f64::from(along);
            for (i, [x, y]) in [[0.0, 0.0], [arm, 0.0], [0.0, arm], [-arm, 0.0], [0.0, -arm]].into_iter().enumerate() {
                m.set_node(level(k) + i as u32, [x, y, z]).unwrap();
            }
        }
        for k in 0..along {
            for tip in 1..=4 {
                let nodes = vec![level(k), level(k) + tip, level(k + 1) + tip, level(k + 1)];
                m.set_element(4 * k + tip, ElementKind::Quad4, nodes).unwrap();
            }
        }
        let nodes = |nodes: Vec<u32>| Set { nodes, ..Set::default() };
        m.add_set("all", Set { elements: (1..=4 * along).collect(), ..Set::default() }).unwrap();
        m.add_material("Mat", Material { elastic: Some(iso(E, 0.3)), ..Material::default() }).unwrap();
        let kind = SectionKind::Shell { thickness, offset: 0.0, points: 3 };
        m.add_section(
            "plates",
            Section { set: "all".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        m.add_step(Step::new("Step", buckle(1, None)), None).unwrap();
        for (name, k, push) in [("low", 0, 1.0), ("high", along, -1.0)] {
            // Each arm's end line gives half its share to the middle and half to its tip.
            m.add_set(name, nodes(vec![level(k)])).unwrap();
            m.add_set(&format!("{name}-tips"), nodes((1..=4).map(|t| level(k) + t).collect())).unwrap();
            m.add_set(&format!("{name}-end"), nodes((0..=4).map(|t| level(k) + t).collect())).unwrap();
            for (set, share) in [(name.to_string(), 0.5), (format!("{name}-tips"), 0.5)] {
                let load = Load::Force { target: Target::Set(set.clone()), vector: [0.0, 0.0, share * push], distribution: Distribution::Total };
                m.add_load(&set, load).unwrap();
                m.set_load_active("Step", &set, true).unwrap();
            }
            let held = BoundaryCondition::Displacement {
                target: Target::Set(format!("{name}-end")),
                values: [Some(0.0), Some(0.0), None, None, None, None],
            };
            m.add_boundary_condition(name, held).unwrap();
            m.set_boundary_condition_active("Step", name, true).unwrap();
        }
        m.add_boundary_condition(
            "along",
            BoundaryCondition::Displacement { target: Target::Set("low".into()), values: [None, None, Some(0.0), None, None, None] },
        )
        .unwrap();
        m.set_boundary_condition_active("Step", "along", true).unwrap();
        let r = solve_buckle(&m, Some("Step"), &Limits::default()).unwrap();
        // It twists: the middle stays, the tips go round.
        let shape = &r.modes[0].shape;
        let at = |label: u32| shape[r.nodes.binary_search(&label).unwrap()];
        let largest = shape.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        assert!((0..=along).all(|k| at(level(k))[0].abs() + at(level(k))[1].abs() < 1e-3 * largest), "no twist");
        r.warnings.iter().any(|w| w.contains("too short for the mesh"))
    };
    assert!(said(3) && !said(6) && !said(20));
}

/// A buckling step's result is its own kind of step result, with the step's name, its nodes and
/// the load factors as the modes' eigenvalues (a buckling mode has no frequency).
#[test]
fn a_buckling_result_is_a_step_result_of_its_own() {
    let mut g = column(L / 2.0, 4, None);
    g.fixed("base", |x| near(x[2], 0.0));
    let r = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap();
    assert_eq!(r.step, "Step");
    assert!(!r.modes.is_empty() && r.found.shift.is_none() && r.found.below_shift.is_none());
    assert!(r.modes.iter().all(|m| m.frequency == 0.0 && m.participation == [0.0; 3] && m.effective_mass == [0.0; 3]));
    assert!(r.modes.windows(2).all(|w| w[0].eigenvalue <= w[1].eigenvalue), "ascending load factors");
    let nodes = r.nodes.clone();
    let wrapped = StepResult::Buckling(r);
    assert_eq!(wrapped.step(), "Step");
    assert_eq!(wrapped.nodes(), nodes.as_slice());
    assert_eq!(wrapped.locate(nodes[0]), Some(Location::Node(0)));
    assert_eq!(wrapped.locate(u32::MAX), None);
}

#[test]
fn buckling_steps_refuse_what_they_cannot_do() {
    // No load: nothing to buckle.
    let mut g = column(L, 4, None);
    g.model.set_load_active("Step", "press", false).unwrap();
    g.fixed("base", |x| near(x[2], 0.0));
    assert!(solve_buckle(&g.model, Some("Step"), &Limits::default()).is_err());
    // Unsupported: a located singular stiffness.
    let g = column(L, 4, None);
    let e = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("singular"), "{e}");
    // A shift that is not finite, and a step of another kind.
    assert!(Procedure::Buckle { modes: 0, shift: None }.validate().is_err());
    assert!(Procedure::Buckle { modes: 1, shift: Some(f64::NAN) }.validate().is_err());
}

/// A clamped–free column given its first buckling mode as an imperfection δ₀ at the top, under a
/// dead end force of half its buckling load: the top's lateral deflection grows to
/// δ₀ / (1 − P/P_cr) = 2 δ₀ (Timoshenko & Gere 1961, §1.12, for the mode-shaped imperfection).
#[test]
fn an_imperfection_from_the_buckling_mode() {
    let mut g = column(L / 2.0, 10, None);
    g.fixed("base", |x| near(x[2], 0.0));
    let critical = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap().modes[0].eigenvalue * B * B;
    let delta0 = 0.01;
    g.node_set("tip", |x| near(x[2], 1.0));
    g.model
        .add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -0.5 * critical], distribution: Distribution::Total })
        .unwrap();
    let settings = NonlinearStatic { imperfection: Some(Imperfection { step: "Step".into(), mode: 1, scale: delta0 }), ..NonlinearStatic::default() };
    let mut nl = Step::new("Push", Procedure::NonlinearStatic(settings));
    nl.boundary_conditions.insert("base".into());
    nl.loads.insert("push".into());
    g.model.add_step(nl, None).unwrap();
    let r = fieldcraft_solver::solve_nonlinear(&g.model, Some("Push"), &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("imperfect geometry")), "{:?}", r.warnings);
    let lateral = r.displacement.iter().map(|u| u[0].hypot(u[1])).fold(0.0, f64::max);
    // The deflection added to δ₀: δ₀ α/(1 − α) = δ₀ at α = ½.
    eprintln!("imperfection {delta0}: added top deflection {lateral:.6e}");
    assert!((lateral / delta0 - 1.0).abs() < 0.05, "{lateral}");
    // A mode the buckling step does not have, or a step that does not buckle.
    let mut bad = g.model.clone();
    let mut s = bad.step("Push").unwrap().clone();
    if let Procedure::NonlinearStatic(n) = &mut s.procedure {
        n.imperfection = Some(Imperfection { step: "Step".into(), mode: 9, scale: delta0 });
    }
    bad.replace_step(s).unwrap();
    assert!(fieldcraft_solver::solve_nonlinear(&bad, Some("Push"), &Limits::default()).is_err());
}
