//! What the fatigue fields cost: the fields on offer are decided without walking the mesh's
//! elements, and the work limit and the cancellation check count node x material x cycle work.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use fieldcraft_model::progress::Progress;
use serde_json::{Value, json};

use super::tests::{assess, bar, give_data};
use crate::fatigue::{self, ELEMENT_WALKS, ON_CHECK};
use crate::results::{Field, available_in};
use crate::{EngineError, Session};

fn walks() -> usize {
    ELEMENT_WALKS.with(Cell::get)
}

/// The bar with the loading `assess` takes, as `give_data` leaves it (an endurance limit of
/// 150 MPa when `endurance`).
fn assessed(loading: Value, mean_stress: &str, endurance: bool) -> Session {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, endurance.then_some(150.0));
    assess(&mut s, loading, mean_stress);
    s
}

/// The sessions the fields are compared over: no assessment, no endurance limit, an endurance
/// limit, a history counted once, a stale solve, a material without fatigue data, a correction
/// whose strength is missing.
fn cases() -> Vec<(&'static str, Session)> {
    let ratio = || json!({"type": "stress_ratio", "ratio": -1});
    let mut no_assessment = Session::default();
    bar(&mut no_assessment);
    give_data(&mut no_assessment, None);
    let once = assessed(json!({"type": "history", "factors": [0, 1, -1, 1], "counting": "once"}), "none", true);
    let mut stale = assessed(ratio(), "none", true);
    stale
        .run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Z", "elastic": {"type": "isotropic", "young": 100000, "poisson": 0}, "density": 7.85e-9}},
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Z", "kind": {"type": "solid"}}},
        ]))
        .unwrap();
    let mut no_data = assessed(ratio(), "none", false);
    no_data.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": null})).unwrap();
    let mut no_strength = Session::default();
    bar(&mut no_strength);
    no_strength.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    no_strength
        .execute(
            "model.material.fatigue",
            &json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000.0, "exponent": -0.1}}}),
        )
        .unwrap();
    assess(&mut no_strength, ratio(), "goodman");
    vec![
        ("no assessment", no_assessment),
        ("no endurance limit", assessed(ratio(), "none", false)),
        ("endurance limit", assessed(ratio(), "none", true)),
        ("once", once),
        ("stale solve", stale),
        ("no fatigue data", no_data),
        ("missing strength", no_strength),
    ]
}

/// The fields on offer, and the errors, are those of the full evaluation over no nodes.
#[test]
fn the_fields_on_offer_are_those_of_the_full_evaluation() {
    for (name, s) in cases() {
        let r = s.latest_result("Pull").unwrap().0;
        let full = fatigue::evaluate(&s.model, r, Some(&[])).map(|e| (e.once, e.endurance)).map_err(|e| e.to_string());
        let quick = fatigue::availability(&s.model, r).map(|a| (a.once, a.endurance)).map_err(|e| e.to_string());
        assert_eq!(quick, full, "{name}");
        let mut expected: Vec<Field> = Field::available(r).collect();
        if let Ok((once, endurance)) = full {
            if !once {
                expected.push(Field::FatigueLogLife);
            }
            expected.push(Field::FatigueDamage);
            if endurance {
                expected.push(Field::FatigueSafetyFactor);
            }
        }
        assert_eq!(available_in(&s.model, r), expected, "{name}");
    }
}

/// Deciding the fields walks no element (the path editor asks on every redraw), where the
/// evaluation of a field does.
#[test]
fn offering_the_fatigue_fields_walks_no_element() {
    let s = assessed(json!({"type": "stress_ratio", "ratio": -1}), "none", true);
    let r = s.latest_result("Pull").unwrap().0;
    let before = walks();
    for _ in 0..3 {
        assert!(available_in(&s.model, r).contains(&Field::FatigueSafetyFactor));
        assert!(Field::form_choices(&s, Some("Pull")).is_some());
    }
    assert_eq!(walks(), before, "the fields are decided from the assessment, the sections and the result");
    fatigue::evaluate(&s.model, r, Some(&[])).unwrap();
    assert_eq!(walks(), before + 1, "an evaluation walks the elements once");
}

/// The fields are evaluated once for a contour, its redraws and the other fatigue fields, and again after an edit of the
/// assessment.
#[test]
fn a_contour_evaluates_the_fatigue_fields_once() {
    let mut s = assessed(json!({"type": "stress_ratio", "ratio": -1}), "none", true);
    let before = walks();
    for field in ["fatigue_log_life", "fatigue_damage", "fatigue_safety_factor", "fatigue_log_life"] {
        let r = s.execute("results.contour", &json!({"step": "Pull", "field": field})).unwrap();
        assert!(r["contour"]["range"].is_object(), "{r}");
        let result = s.result("Pull").unwrap();
        let field = Field::parse(field).unwrap();
        let bits = |v: Vec<f64>| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let kept = bits(s.field_values(result, field, Default::default()).unwrap());
        assert_eq!(walks(), before + 1);
        let own = bits(crate::results::field_values(&s.model, result, field, Default::default()).unwrap());
        assert_eq!(kept, own);
        ELEMENT_WALKS.with(|w| w.set(before + 1));
    }
    assess(&mut s, json!({"type": "stress_ratio", "ratio": 0}), "none");
    let before = walks();
    s.execute("results.deformed", &json!({})).unwrap();
    assert_eq!(walks(), before + 1, "the assessment changed");
}

/// The bar in two materials with node 6 in both (the load is `loading`): its index among the
/// result's nodes.
fn shared_node(loading: Value) -> (Session, usize) {
    let mut s = Session::default();
    bar(&mut s);
    s.run_script(&json!([
        {"command": "model.set.create", "params": {"name": "near", "elements": [1, 2, 3, 4, 5]}},
        {"command": "model.set.create", "params": {"name": "half", "elements": [6, 7, 8, 9, 10]}},
        {"command": "model.section.edit", "params": {"name": "bar", "set": "near", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.material.create", "params": {"name": "Z", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0}, "density": 7.85e-9}},
        {"command": "model.section.create", "params": {"name": "second", "set": "half", "material": "Z", "kind": {"type": "solid"}}},
    ]))
    .unwrap();
    s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    for name in ["Steel", "Z"] {
        s.execute(
            "model.material.fatigue",
            &json!({"name": name, "fatigue": {"curve": {"type": "basquin", "coefficient": 1000.0, "exponent": -0.1}}}),
        )
        .unwrap();
    }
    assess(&mut s, loading, "none");
    let index = s.result("Pull").unwrap().nodes().iter().position(|n| *n == 6).unwrap();
    (s, index)
}

/// A history with many distinct cycles (each rise a little larger than the last).
fn long_history() -> Value {
    let factors: Vec<f64> = (0..20_000).map(|i| if i % 2 == 0 { 1.0 + i as f64 * 1e-5 } else { -1.0 }).collect();
    json!({"type": "history", "factors": factors})
}

/// The limit counts what is dispatched: at a node of two materials every cycle is assessed twice.
#[test]
fn the_work_limit_counts_each_material_at_a_node() {
    let (s, shared) = shared_node(long_history());
    let r = s.result("Pull").unwrap();
    let cycles = fatigue::evaluate(&s.model, r, Some(&[shared])).unwrap().cycles.len();
    assert!(cycles > 4096, "{cycles}");
    let refused = |limit, node| fatigue::evaluate_within(&s.model, r, Some(&[node]), limit).map(|_| ()).map_err(|e| e.to_string());
    // Passes the count of nodes times cycles, and exceeds the count with the materials.
    let e = refused(cycles, shared).unwrap_err();
    assert!(e.contains("more than") && e.contains(&cycles.to_string()), "{e}");
    assert!(refused(2 * cycles - 1, shared).is_err());
    refused(2 * cycles, shared).unwrap();
    // A node of one material counts once.
    let one = r.nodes().iter().position(|n| *n == 1).unwrap();
    refused(cycles, one).unwrap();
    assert!(refused(cycles - 1, one).is_err());
}

/// A cancel is seen inside one large batch (one node, two materials, tens of thousands of cycles),
/// before the second material's batch.
#[test]
fn a_cancel_inside_a_large_batch_is_seen() {
    let (s, shared) = shared_node(long_history());
    let r = s.result("Pull").unwrap();
    let progress = Progress::new();
    let checks = Rc::new(Cell::new(0));
    let at = Rc::new(RefCell::new(Vec::new()));
    let hook = {
        let (progress, checks, at) = (progress.clone(), checks.clone(), at.clone());
        move |work: usize| {
            checks.set(checks.get() + 1);
            at.borrow_mut().push(work);
            if checks.get() == 2 {
                progress.cancel();
            }
        }
    };
    ON_CHECK.with(|h| *h.borrow_mut() = Some(Box::new(hook)));
    let out = fieldcraft_model::progress::scoped(Some(progress), || fatigue::evaluate(&s.model, r, Some(&[shared])));
    ON_CHECK.with(|h| *h.borrow_mut() = None);
    assert!(matches!(out, Err(EngineError::Model(fieldcraft_model::Error::Cancelled))), "{:?}", out.map(|_| ()));
    // Checked before each material's batch of cycles: the cancel at the second is seen there, with
    // one batch (the first material's cycles) done.
    let cycles = fatigue::evaluate(&s.model, r, Some(&[shared])).unwrap().cycles.len();
    assert_eq!((checks.get(), at.borrow().clone()), (2, vec![cycles, 2 * cycles]));
}
