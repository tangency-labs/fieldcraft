//! The warning of `results.fatigue` about a life read in a sharp inner corner.

use serde_json::{Value, json};

use super::tests::{B, SIGMA_F};
use crate::Session;

/// The warning about a sharp corner in the fatigue reply of `r`.
pub(super) fn corner_warned(r: &Value) -> bool {
    r["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("sharp inner corner"))
}

/// Blocks of one body with the given element kind and size, held at `back` and loaded at `end` by
/// `force`, solved and assessed.
fn held_and_pulled(kind: &str, size: f64, blocks: &[([[f64; 2]; 3], Value)], force: [f64; 3], more: &[Value]) -> Session {
    let mut s = Session::default();
    s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
    for ([x, y, z], faces) in blocks {
        let corners: Vec<[f64; 3]> = [0, 1].iter().flat_map(|k| [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, j)| [x[i], y[j], z[*k]])).collect();
        let n = |c: &[f64; 2]| ((c[1] - c[0]) / size).round() as usize;
        s.execute("mesh.block", &json!({"body": "P", "kind": kind, "corners": corners, "divisions": [n(x), n(y), n(z)], "faces": faces})).unwrap();
    }
    let script = json!([
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "P"}]}},
        {"command": "model.set.create", "params": {"name": "back", "geometry": [{"body": "P", "face": "back"}]}},
        {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "P", "face": "end"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0}, "fatigue": {"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}}}},
        {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "b", "type": "fixed", "target": {"set": "back"}}},
        {"command": "model.load.create", "params": {"name": "l", "type": "traction", "set": "end", "vector": force}},
        {"command": "model.step.create", "params": {"name": "S", "procedure": {"type": "static"}, "boundary_conditions": ["b"], "loads": ["l"]}},
        {"command": "solve.static", "params": {}},
        {"command": "model.fatigue.set", "params": {"step": "S", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "max_abs_principal", "mean_stress": "none"}},
    ]);
    s.run_script(&script).unwrap();
    s.run_script(&json!(more)).unwrap();
    s
}

/// An arm on a block without a fillet: the life falls with every finer mesh, and the reply says why.
/// Over a set away from the corner it does not.
#[test]
fn a_life_read_in_a_sharp_corner_says_so() {
    let thirds = [[-30.0, -10.0], [-10.0, 10.0], [10.0, 30.0]];
    let mut blocks = vec![([[0.0, 60.0], [-10.0, 10.0], [-10.0, 10.0]], json!({"4": "end", "2": "top"}))];
    for y in thirds {
        blocks.extend(thirds.map(|z| ([[-20.0, 0.0], y, z], json!({"6": "back"}))));
    }
    for kind in ["hex8", "hex20"] {
        let lives = [10.0, 5.0].map(|size| {
            let far = json!({"command": "model.set.create", "params": {"name": "far", "geometry": [{"body": "P", "face": "end"}]}});
            let mut s = held_and_pulled(kind, size, &blocks, [0.0, 0.0, -5.0], &[far]);
            let r = s.execute("results.fatigue", &json!({"step": "S"})).unwrap();
            assert!(corner_warned(&r), "{kind} {size}: {r}");
            assert!(!corner_warned(&s.execute("results.fatigue", &json!({"step": "S", "set": "far"})).unwrap()));
            let once = json!({"step": "S", "loading": {"type": "history", "factors": [0, 1, -1, 0], "counting": "once"}, "measure": "max_abs_principal", "mean_stress": "none"});
            s.execute("model.fatigue.set", &once).unwrap();
            let damage = s.execute("results.fatigue", &json!({"step": "S"})).unwrap();
            assert!(damage["warnings"].to_string().contains("the largest damage is read in a sharp inner corner"), "{damage}");
            r["min_life"]["life"].as_f64().unwrap()
        });
        assert!(lives[1] < 0.8 * lives[0], "{kind}: {lives:?}");
    }
}

/// An L-shaped bar pulled along its length has a sharp corner all along it, but the stress is the
/// same everywhere: its life is right, and there is no warning.
#[test]
fn a_sharp_corner_that_does_not_decide_the_life_is_not_warned_of() {
    let names = || json!({"6": "back", "4": "end"});
    let x = [0.0, 60.0];
    let blocks = [([x, [0.0, 10.0], [0.0, 10.0]], names()), ([x, [10.0, 30.0], [0.0, 10.0]], names()), ([x, [0.0, 10.0], [10.0, 30.0]], names())];
    for kind in ["hex8", "hex20"] {
        let mut s = held_and_pulled(kind, 5.0, &blocks, [100.0, 0.0, 0.0], &[]);
        assert!(!s.model.sharp_corners().nodes.is_empty());
        let r = s.execute("results.fatigue", &json!({"step": "S"})).unwrap();
        assert!(!corner_warned(&r), "{kind}: {r}");
    }
}

/// A corner decides by its damage, which has the mean stress in it: 1.5 times that of every other
/// node, or a failure at once where no other node fails.
#[test]
fn a_corner_decides_by_the_damage() {
    let point = |damage: f64, static_failure: bool| fieldcraft_fem::fatigue::Point {
        damage,
        life: if static_failure { 0.0 } else { 1.0 / damage },
        safety_factor: None,
        strength_factor: None,
        amplitude: 100.0,
        mean: 0.0,
        equivalent: 100.0,
        static_failure,
        extrapolated: false,
    };
    let decides = |here: (f64, bool), next: (f64, bool)| crate::fatigue::decides(&point(here.0, here.1), &point(next.0, next.1));
    assert!(decides((1.6e-6, false), (1e-6, false)) && !decides((1.4e-6, false), (1e-6, false)));
    assert!(decides((1e-6, false), (0.0, false)));
    assert!(decides((1.0, true), (0.9, false)) && !decides((3.0, true), (1.0, true)) && !decides((1e-6, false), (1.0, true)));
}
