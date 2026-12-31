//! Linear static steps solved in turn on one factorization (#1779): the same results as separate
//! solves, bit for bit, on any number of threads, and a new factor exactly when a step holds
//! other degrees of freedom.

mod common;

use common::*;
use fieldcraft_model::{BoundaryCondition, CouplingKind, Distribution, ElementKind, Load, Model, Procedure, Step, Target};
use fieldcraft_solver::{Limits, StaticResult, StaticShared, solve_static, solve_static_with};

fn set(name: &str) -> Target {
    Target::Set(name.into())
}

fn step(model: &mut Model, name: &str, supports: &[&str], loads: &[&str]) {
    let mut s = Step::new(name, Procedure::Static {});
    s.boundary_conditions = supports.iter().map(ToString::to_string).collect();
    s.loads = loads.iter().map(ToString::to_string).collect();
    model.add_step(s, None).unwrap();
}

/// A clamped bar with a kinematic coupling at its middle, so that some degrees of freedom depend
/// on others, under six steps: three on the clamp alone, two that also hold the tip, at zero and
/// moved, and one on the clamp again.
fn bar() -> Model {
    let mut g = grid([4, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::Static {});
    g.fixed("clamp", |q| near(q[0], 0.0));
    g.node_set("tip", |q| near(q[0], 1.0));
    g.node_set("everything", |_| true);
    g.couple("RP", [2.0, 0.5, 0.5], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 0.5));
    let mut m = g.model;
    let force = |target, vector| Load::Force { target, vector, distribution: Distribution::Total };
    m.add_load("pull", force(set("tip"), [1.0, 0.0, 0.0])).unwrap();
    m.add_load("bend", force(set("tip"), [0.0, 0.3, -0.7])).unwrap();
    m.add_load("push", force(Target::ReferencePoint("RP".into()), [0.0, 0.0, 2.0])).unwrap();
    for (name, x) in [("held", 0.0), ("moved", 0.01)] {
        let values = [Some(x), None, None, None, None, None];
        m.add_boundary_condition(name, BoundaryCondition::Displacement { target: set("tip"), values }).unwrap();
    }
    step(&mut m, "Pull", &["clamp"], &["pull"]);
    step(&mut m, "Bend", &["clamp"], &["bend"]);
    step(&mut m, "Push", &["clamp"], &["push", "bend"]);
    step(&mut m, "Held", &["clamp", "held"], &["bend"]);
    step(&mut m, "Moved", &["clamp", "moved"], &["push"]);
    step(&mut m, "Again", &["clamp"], &["pull", "push"]);
    m
}

const STEPS: [&str; 6] = ["Pull", "Bend", "Push", "Held", "Moved", "Again"];

#[test]
fn steps_on_one_factor_give_the_bits_of_separate_solves() {
    let m = bar();
    let limits = Limits::default();
    let apart: Vec<StaticResult> = STEPS.iter().map(|s| solve_static(&m, Some(s), &limits).unwrap()).collect();
    assert_ne!(apart[0].displacement, apart[1].displacement);
    assert!(apart[4].displacement.iter().any(|u| u[0] == 0.01), "the moved tip");
    let text: Vec<String> = apart.iter().map(|r| format!("{r:?}")).collect();
    for threads in [1, 2, 7] {
        let mut shared = StaticShared::default();
        let mut made = Vec::new();
        for (s, expected) in STEPS.iter().zip(&text) {
            let r = fieldcraft_parallel::with_threads(threads, || solve_static_with(&m, Some(s), &limits, &mut shared)).unwrap();
            // The text of a number tells its bits, the sign of a zero too.
            assert!(format!("{r:?}") == *expected, "step {s} on {threads} threads");
            made.push(shared.factorizations());
        }
        // A prescribed value is a load: only which degrees of freedom are held counts.
        assert_eq!(made, [1, 1, 1, 2, 2, 3], "{threads} threads");
    }
}

/// A step that fails leaves what is shared fit for the next one, and other caps start afresh.
#[test]
fn a_failed_step_and_other_caps_do_not_reach_the_next_solve() {
    let mut m = bar();
    step(&mut m, "Loose", &[], &["pull"]);
    let limits = Limits::default();
    let mut shared = StaticShared::default();
    let expected = solve_static(&m, Some("Pull"), &limits).unwrap();
    solve_static_with(&m, Some("Pull"), &limits, &mut shared).unwrap();
    let alone = solve_static(&m, Some("Loose"), &limits).unwrap_err().to_string();
    assert_eq!(solve_static_with(&m, Some("Loose"), &limits, &mut shared).unwrap_err().to_string(), alone);
    assert_eq!(solve_static_with(&m, Some("Pull"), &limits, &mut shared).unwrap(), expected);
    let tight = Limits { max_factor_entries: 10, ..limits };
    assert!(solve_static_with(&m, Some("Pull"), &tight, &mut shared).unwrap_err().to_string().contains("limit"));
    assert_eq!(solve_static_with(&m, Some("Pull"), &limits, &mut shared).unwrap(), expected);
}
