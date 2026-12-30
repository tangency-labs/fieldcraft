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

/// A simply supported square plate, side 100 and thickness 1, pressed in one direction (a quarter of it by
/// symmetry) in `n` × `n` × 2 hex8: the first load factor over Bryan's 4 π² D / (b² t) (Timoshenko & Gere,
/// §9.2), and the percentage the warning names.
fn plate(n: usize, formulation: Formulation) -> (f64, Option<f64>) {
    let (e, nu, b, t) = (210e3, 0.3, 100.0, 1.0);
    let mut g = grid([n, n, 2], ElementKind::Hex8, |x| [b / 2.0 * x[0], b / 2.0 * x[1], t * x[2]]);
    g.define(iso(e, nu), None, formulation, buckle(1, None));
    g.face_set("edge", |x| near(x[0], 0.0));
    g.load("press", Load::Pressure { set: "edge".into(), magnitude: 1.0 });
    g.node_set("rest", |x| (near(x[0], 0.0) || near(x[1], 0.0)) && near(x[2], 0.5));
    g.bc("rest", BoundaryCondition::Displacement { target: Target::Set("rest".into()), values: [None, None, Some(0.0), None, None, None] });
    g.symmetry("x", Symmetry::X, |x| near(x[0], 1.0));
    g.symmetry("y", Symmetry::Y, |x| near(x[1], 1.0));
    let r = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap();
    let named = r.warnings.iter().find(|w| w.contains("the lowest buckling load factor is at least"));
    let named = named.map(|w| w.split("at least ").nth(1).unwrap().split(' ').next().unwrap().parse().unwrap());
    (r.modes[0].eigenvalue / (4.0 * std::f64::consts::PI.powi(2) * e * t.powi(3) / (12.0 * (1.0 - nu * nu)) / (b * b * t)), named)
}

/// Plain hex8 make a thin plate buckle at many times its load, evenly pressed, so that nothing in its
/// preload shows it: the warning says by how much at least. With incompatible modes it is Bryan's load.
#[test]
fn first_order_hexahedra_that_raise_a_buckling_load_say_how_much() {
    for n in [8, 16] {
        let (stiff, named) = plate(n, Formulation::default());
        let (soft, silent) = plate(n, Formulation { incompatible_modes: true, ..Formulation::default() });
        let (named, really) = (named.unwrap(), 100.0 * (stiff / soft - 1.0));
        eprintln!("{n} × {n} × 2 hex8: {stiff:.3} of Bryan's load, at least {named} % named, {really:.1} % too high; incompatible modes {soft:.4}");
        assert!((soft - 1.0).abs() < 0.03 && silent.is_none(), "{soft} {silent:?}");
        assert!(named < really + 0.5 && named > 0.75 * really, "{named} against {really}");
    }
}

/// A column that is bent before it buckles: the preload has the same advice to give, which is given once.
#[test]
fn a_bent_column_is_told_once_that_its_elements_are_too_stiff() {
    let mut g = grid([1, 1, 10], ElementKind::Hex8, |x| [B * x[0], B * x[1], L * x[2]]);
    g.define(iso(E, 0.0), None, Formulation::default(), buckle(1, None));
    g.fixed("base", |x| near(x[2], 0.0));
    g.face_set("end", |x| near(x[2], 1.0));
    g.load("press", Load::Pressure { set: "end".into(), magnitude: 1.0 });
    g.load("push", Load::Traction { set: "end".into(), vector: [0.5, 0.0, 0.0] });
    let said = solve_buckle(&g.model, Some("Step"), &Limits::default()).unwrap().warnings;
    let stiff: Vec<_> = said.iter().filter(|w| w.contains("too stiff")).collect();
    assert!(stiff.len() == 1 && stiff[0].contains("buckling load factor"), "{said:?}");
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
