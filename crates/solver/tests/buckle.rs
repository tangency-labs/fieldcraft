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
    let settings = NonlinearStatic { imperfection: Some(Imperfection::new("Step", 1, delta0)), ..NonlinearStatic::default() };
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
        n.imperfection = Some(Imperfection::new("Step", 9, delta0));
    }
    bad.replace_step(s).unwrap();
    assert!(fieldcraft_solver::solve_nonlinear(&bad, Some("Push"), &Limits::default()).is_err());
}

/// The column of `an_imperfection_from_the_buckling_mode` with the same bow measured along its
/// centreline, w = δ₀ (1 − cos(πz/2H)), the exact shape of its first mode: under half its buckling
/// load the top again deflects by δ₀ more. A shift of every point changes nothing, and points that
/// stop short of the top are refused.
#[test]
fn a_measured_bow_grows_as_theory_says() {
    let height = L / 2.0;
    let mut g = column(height, 10, None);
    g.fixed("base", |x| near(x[2], 0.0));
    let critical = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap().modes[0].eigenvalue * B * B;
    let delta0 = 0.01;
    g.node_set("tip", |x| near(x[2], 1.0));
    g.model
        .add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -0.5 * critical], distribution: Distribution::Total })
        .unwrap();
    let points = |shift: f64, upto: usize| -> Vec<[f64; 6]> {
        (0..=upto)
            .map(|i| height * i as f64 / 20.0)
            .map(|z| [B / 2.0, B / 2.0, z, shift + delta0 * (1.0 - (std::f64::consts::PI * z / (2.0 * height)).cos()), 0.0, 0.0])
            .collect()
    };
    let solve = |name: &str, points: Vec<[f64; 6]>| {
        let shape = InitialShape { points, reach: 1.3, remove_rigid_motion: false };
        let settings = NonlinearStatic { initial_shape: Some(Box::new(shape)), ..NonlinearStatic::default() };
        let mut model = g.model.clone();
        let mut nl = Step::new(name, Procedure::NonlinearStatic(settings));
        nl.boundary_conditions.insert("base".into());
        nl.loads.insert("push".into());
        model.add_step(nl, None).unwrap();
        fieldcraft_solver::solve_nonlinear(&model, Some(name), &Limits::default())
    };
    let r = solve("Push", points(0.0, 20)).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("measured geometry")), "{:?}", r.warnings);
    let lateral = |r: &fieldcraft_solver::StaticResult| r.displacement.iter().map(|u| u[0].hypot(u[1])).fold(0.0, f64::max);
    let added = lateral(&r);
    eprintln!("measured bow {delta0}: added top deflection {added:.6e}");
    assert!((added / delta0 - 1.0).abs() < 0.05, "{added}");
    let shifted = lateral(&solve("Push", points(0.3, 20)).unwrap());
    assert!((shifted / added - 1.0).abs() < 1e-6, "{shifted} against {added}");
    let e = solve("Push", points(0.0, 16)).unwrap_err().to_string();
    assert!(e.contains("does not cover"), "{e}");
}

/// A vibration mode seeds an imperfection as a buckling mode does: a clamped–free column's first
/// mode is close to its buckling shape, so under half the buckling load the top moves by about the
/// imperfection again.
#[test]
fn an_imperfection_from_a_vibration_mode() {
    let mut g = grid([2, 2, 10], ElementKind::Hex20, |x| [B * x[0], B * x[1], L / 2.0 * x[2]]);
    g.define(iso(E, 0.0), Some(1.0), Formulation::default(), Procedure::Frequency { modes: 2, min_hz: None, max_hz: None });
    g.fixed("base", |x| near(x[2], 0.0));
    g.node_set("tip", |x| near(x[2], 1.0));
    let vector = [0.0, 0.0, -0.5 * engesser(L)];
    g.model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector, distribution: Distribution::Total }).unwrap();
    let delta0 = 0.01;
    let settings = NonlinearStatic { imperfection: Some(Imperfection::new("Step", 1, delta0)), ..NonlinearStatic::default() };
    let mut nl = Step::new("Push", Procedure::NonlinearStatic(settings));
    nl.boundary_conditions.insert("base".into());
    nl.loads.insert("push".into());
    g.model.add_step(nl, None).unwrap();
    let r = fieldcraft_solver::solve_nonlinear(&g.model, Some("Push"), &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("of frequency step `Step`")), "{:?}", r.warnings);
    assert!(r.warnings.iter().any(|w| w.contains("same eigenvalue")), "the square section's two planes: {:?}", r.warnings);
    // The largest component is δ₀; the direction in the section's plane is the solver's.
    let lateral = r.displacement.iter().map(|u| u[0].abs().max(u[1].abs())).fold(0.0, f64::max);
    eprintln!("vibration mode {delta0}: added top deflection {lateral:.6e}");
    assert!((lateral / delta0 - 1.0).abs() < 0.2, "{lateral}");
}
