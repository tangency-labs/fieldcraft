//! The cavity of issue #2061: a 30 mm cube with perfectly conducting walls, whose first groups are
//! three modes at 7.066176 GHz and two at 8.654263 GHz.

use std::collections::BTreeMap;

use serde_json::{Value, json};

use super::{asked, groups_up_to, matched};
use crate::Session;

const SPEED: f64 = 299_792_458.0;

fn cube(modes: u32, permittivity: f64, walls: &[&str]) -> Session {
    let mut s = Session::default();
    let l = 30;
    let walls: Vec<Value> = walls.iter().map(|w| json!({"body": "Box", "face": w})).collect();
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
        {"command": "mesh.block", "params": {"body": "Box", "kind": "tet4", "corners": [[0, 0, 0], [l, 0, 0], [l, l, 0], [0, l, 0], [0, 0, l], [l, 0, l], [l, l, l], [0, l, l]], "divisions": [3, 3, 3], "faces": {"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"}}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Box"}]}},
        {"command": "model.set.create", "params": {"name": "walls", "geometry": walls}},
        {"command": "model.material.create", "params": {"name": "Fill", "electromagnetic": {"permittivity": permittivity, "permeability": 1}}},
        {"command": "model.section.create", "params": {"name": "fill", "set": "all", "material": "Fill", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "pec", "type": "perfect_conductor", "target": {"set": "walls"}}},
        {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "cavity", "modes": modes, "order": 2}, "boundary_conditions": ["pec"]}},
    ]))
    .unwrap();
    s
}

const CLOSED: [&str; 6] = ["x0", "x1", "y0", "y1", "z0", "z1"];

fn check(s: &mut Session) -> Value {
    s.execute("model.check.cavity", &json!({"step": "Modes"})).unwrap()
}

fn near(v: &Value, want: f64, tolerance: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= tolerance * want.abs())
}

#[test]
fn a_cube_is_predicted_in_groups_and_its_modes_are_matched_to_them() {
    let mut s = cube(5, 1.0, &CLOSED);
    let r = check(&mut s);
    assert!(r["applies"] == true && r["status"] == "unsolved" && r["groups"].as_array().is_some_and(|g| g.len() == 2), "{r}");
    let [first, second] = [&r["groups"][0], &r["groups"][1]];
    assert!(near(&first["frequency"], 7.066_176e9, 1e-6) && first["multiplicity"] == 3, "{r}");
    assert!(near(&second["frequency"], 8.654_263e9, 1e-6) && second["multiplicity"] == 2 && second["indices"] == json!([[1, 1, 1]]), "{r}");
    s.execute("solve.cavity", &json!({"step": "Modes"})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "compared" && r["complete"] == true && r["ambiguous"] == json!([]), "{r}");
    let first = &r["groups"][0];
    // 7.062267 to 7.080076 GHz on this mesh: 0.2 % from the closed form.
    assert!(first["found"] == 3 && first["largest_distance"].as_f64().is_some_and(|d| d > 0.0 && d < 3e-3 * 7.07e9), "{r}");
}

#[test]
fn a_filling_scales_every_group_and_other_problems_get_none() {
    let r = check(&mut cube(5, 4.0, &CLOSED));
    assert!(near(&r["groups"][0]["frequency"], 3.533_088e9, 1e-6) && near(&r["groups"][1]["frequency"], 4.327_131e9, 1e-6), "{r}");
    let mut s = cube(2, 1.0, &CLOSED);
    let r = check(&mut s);
    assert!(r["groups"].as_array().is_some_and(|g| g.len() == 1) && r["groups"][0]["requested"] == 2, "{r}");
    s.execute("solve.cavity", &json!({"step": "Modes"})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "compared" && r["complete"] == false, "{r}");
    let r = check(&mut cube(5, 1.0, &CLOSED[..5]));
    assert!(r["applies"] == false && r.get("groups").is_none() && r["reasons"].to_string().contains("the cavity is open"), "{r}");
}

#[test]
fn modes_are_matched_by_frequency_in_any_order() {
    let asked = asked([0.03; 3], SPEED, 5, 0.0, f64::INFINITY).unwrap();
    assert_eq!(asked.requested.values().copied().collect::<Vec<_>>(), [3, 2]);
    let solved = [7.062e9, 7.080e9, 7.081e9, 8.66e9, 8.67e9];
    let (found, ambiguous) = matched(&asked.groups, &solved);
    assert!(found[&0].len() == 3 && found[&1].len() == 2 && ambiguous.is_empty(), "{found:?}");
    let (mixed, _) = matched(&asked.groups, &[7.081e9, 7.062e9, 7.080e9, 8.66e9, 8.67e9]);
    assert!(mixed[&0].len() == 3 && mixed[&1] == found[&1]);
    // Halfway between two groups, and far below the first one.
    let (_, ambiguous) = matched(&asked.groups, &[7.8e9, 1.0]);
    assert_eq!(ambiguous, [1.0, 7.8e9]);
}

/// A 20 × 10 × 15 mm box by hand: (1, 0, 1) is the lowest, at c/2 √(50² + 66.7²).
#[test]
fn groups_are_counted_in_a_band_and_within_a_limit() {
    let sides = [0.02, 0.01, 0.015];
    let all = asked(sides, SPEED, 6, 0.0, f64::INFINITY).unwrap();
    assert!((all.groups[0].frequency - 0.5 * SPEED * 50.0_f64.hypot(1.0 / 0.015)).abs() < 1.0 && all.groups[0].indices == [[1, 0, 1]]);
    let second = all.groups[1].frequency;
    let band = asked(sides, SPEED, 6, 1.001 * all.groups[0].frequency, 1.001 * second).unwrap();
    assert_eq!(band.requested.keys().copied().collect::<Vec<_>>(), [1]);
    // A limit between the three nearly equal first modes of a cube: two are below it, of a group of three.
    let split = asked([0.03, 0.030_000_015, 0.03], SPEED, 5, 0.0, 7_066_175_116.741_325).unwrap();
    assert!(split.requested == BTreeMap::from([(0, 2)]) && split.groups[0].multiplicity == 3, "{:?}", split.requested);
    let above = asked([0.03, 0.030_000_015, 0.03], SPEED, 1, 7_066_175_116.741_325, f64::INFINITY).unwrap();
    assert_eq!(above.requested, BTreeMap::from([(0, 1)]));
    // A band without a resonance asks for nothing; far too many modes are refused.
    assert!(asked(sides, SPEED, 6, 1.0, 2.0).unwrap().requested.is_empty());
    assert!(asked(sides, SPEED, usize::MAX, 0.0, f64::INFINITY).is_none());
    assert!(groups_up_to(sides, SPEED, f64::INFINITY).is_none() && groups_up_to(sides, SPEED, f64::NAN).is_none());
}
