//! `mesh.smooth` and `mesh.untangle`: the guarded smoother of `mesh.node.relax` ([`fieldcraft_mesh::relax`])
//! over whole bodies, and round the inverted solid elements alone.
//!
//! Untangling maximises the worst quality round each node, which is negative while an element is inverted, so
//! the same moves that improve a valid mesh turn an inverted element back (L. A. Freitag, P. Plassmann, *Local
//! optimization-based simplicial mesh untangling and improvement*, IJNME 49:109–125, 2000). It moves only the
//! nodes near the inverted elements, and reaches one layer of elements further out while that is not enough.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_mesh::quality::{Validity, element_validity};
use fieldcraft_mesh::relax::{self, MAX_ITERATIONS, Relaxed};
use fieldcraft_model::Model;
use serde_json::{Value, json};

use super::relax::{body_nodes, design_geometry, quality_json, relax_weighted, touched};
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes the tries of one untangling move together: five times the most of one try.
const MAX_TRIED: usize = 5 * relax::MAX_NODES;
/// Most elements listed as still inverted.
const LISTED: usize = 20;

pub const SMOOTH: CommandSpec = CommandSpec {
    id: "mesh.smooth",
    label: "Smooth",
    params: r#"{"bodies"?: ["Body1"] (default the whole mesh), "iterations"?: 5 (sweeps, 1..=100), "strength"?: 1 (0..1], "field"?: "Name" (the relaxation field to keep; default Relax1, Relax2, …), "reapply"?: false (apply the field again after each remesh of these bodies)} — smooths the whole mesh as mesh.node.relax smooths a region: each corner node moves toward its neighbours' centroid, or up the worst element's quality, and a move is kept only when the worst element around the node does not get worse and none is inverted. Nodes on the geometry stay on it: they slide on their face or edge, and those on vertices, or on a skin of unknown geometry, are held; mid-side nodes follow. At most 200000 nodes: give `bodies` for more. Replies as mesh.node.relax does. One undo step"#,
    form: Some(super::forms::MESH_SMOOTH),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: smooth,
};

pub const UNTANGLE: CommandSpec = CommandSpec {
    id: "mesh.untangle",
    label: "Untangle",
    params: r#"{"bodies"?: ["Body1"] (default the whole mesh), "iterations"?: 100 (most sweeps of each try, 1..=100; a try ends when no node moves)} — repairs inverted solid elements (their Jacobian is not certified positive) by moving the nodes round them, on the geometry as mesh.node.relax moves them: first the elements' own, then one more layer of elements round them at a time, until none is left inverted, the bodies have no more nodes a try would move more than 200000 or the tries together more than 1000000. No valid element is inverted, and the worst never gets worse. Replies the elements `inverted` {before, after}, the first twenty `remaining` by label, `stopped` {layers, reason: "node cap" | "work cap" | "no more nodes"} when some are left (the layers tried, and what ended the search), the nodes `moved`, the `max_displacement` and the moved region's quality `before` and `after`. Elements that stay inverted are often held by nodes on the skin or by the geometry: remesh there. One undo step"#,
    form: Some(super::forms::MESH_UNTANGLE),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: untangle,
};

/// The nodes of `bodies`, or of the whole mesh.
fn region(m: &Model, p: &Value) -> Result<BTreeSet<u32>> {
    Ok(match body_nodes(m, p)? {
        Some((_, nodes)) => nodes,
        None => m.elements().values().flat_map(|e| e.nodes.iter().copied()).collect(),
    })
}

/// Refuse `nodes` that hold a shell element, told by the elements themselves: a shell mesh need not be of a
/// body known to be a surface.
fn refuse_shells(m: &Model, nodes: &BTreeSet<u32>) -> Result<()> {
    match m.elements().iter().find(|(_, e)| e.kind.dimension() == 2 && e.nodes.iter().all(|n| nodes.contains(n))) {
        Some((label, _)) => {
            Err(EngineError::Params(format!("not supported yet: smoothing a shell mesh (element {label}); give the `bodies` of solid meshes")))
        }
        None => Ok(()),
    }
}

fn smooth(s: &mut Session, p: &Value) -> Result<Value> {
    let strength = super::optional_number(p, "strength", 1.0)?;
    if !(strength > 0.0 && strength <= 1.0) {
        return Err(EngineError::param("strength", ProblemKind::NotInRange { min: 0.0, max: 1.0 }));
    }
    let nodes = region(&s.model, p)?;
    refuse_shells(&s.model, &nodes)?;
    let weights = relax::uniform_weights(&s.model, &nodes, strength)?;
    relax_weighted(s, p, &weights, None)
}

/// The solid elements with all their nodes among `nodes` that are not certified valid with the nodes of
/// `moved` at their new places; `None` when there are no solid elements among them.
fn inverted(m: &Model, nodes: &BTreeSet<u32>, moved: &BTreeMap<u32, [f64; 3]>) -> Result<Option<BTreeSet<u32>>> {
    let (mut out, mut solids) = (BTreeSet::new(), false);
    for (i, (&label, e)) in m.elements().iter().enumerate() {
        if i % 4096 == 0 {
            fieldcraft_model::progress::check()?;
        }
        if e.kind.dimension() != 3 || !e.nodes.iter().all(|n| nodes.contains(n)) {
            continue;
        }
        solids = true;
        let xyz: Vec<[f64; 3]> = e.nodes.iter().filter_map(|n| moved.get(n).copied().or_else(|| m.node(*n).map(|n| n.xyz))).collect();
        // Kinds the check does not take are left alone.
        if element_validity(e.kind, &xyz).is_ok_and(|check| check.validity != Validity::Valid) {
            out.insert(label);
        }
    }
    Ok(solids.then_some(out))
}

/// A try's moves, and the elements they leave inverted.
type Try = (Relaxed, BTreeSet<u32>);

/// Untangle `before` with the nodes of the elements themselves, then with one more layer of elements round
/// them at a time within the nodes `all`, each try from the mesh as it was, until none is inverted. The try
/// that leaves the fewest, and why the search ended when it left some: `weigh` refused more nodes, the
/// tries would move more than `most` together, or there are no more nodes.
fn reach_out(
    s: &Session,
    all: &BTreeSet<u32>,
    before: &BTreeSet<u32>,
    iterations: usize,
    most: usize,
    weigh: &dyn Fn(&Model, &BTreeSet<u32>) -> fieldcraft_mesh::Result<BTreeMap<u32, f64>>,
) -> Result<(Option<Try>, Option<Value>)> {
    let m = &s.model;
    let mut nodes: BTreeSet<u32> = before.iter().filter_map(|l| m.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect();
    let mut best: Option<Try> = None;
    let (mut layers, mut tried) = (0, 0usize);
    // Each turn adds a node of `all` or is the last.
    loop {
        let weights = match weigh(m, &nodes) {
            Ok(weights) => weights,
            // Further out there are too many nodes: what the nearer ones gave stands.
            Err(e) if e.is_limit() && best.is_some() => return Ok((best, Some(json!({"layers": layers, "reason": "node cap"})))),
            Err(e) => return Err(e.into()),
        };
        tried = tried.saturating_add(weights.len());
        if best.is_some() && tried > most {
            return Ok((best, Some(json!({"layers": layers, "reason": "work cap"}))));
        }
        layers += 1;
        let geometry = design_geometry(s, &touched(m, &weights), true)?;
        let r = relax::relax(m, &weights, iterations, &geometry)?;
        let left = inverted(m, all, &r.positions)?.unwrap_or_default();
        if left.is_empty() {
            return Ok((Some((r, left)), None));
        }
        if best.as_ref().is_none_or(|b| left.len() < b.1.len()) {
            best = Some((r, left));
        }
        let mut wider = touched(m, &nodes.iter().map(|n| (*n, 1.0)).collect());
        wider.retain(|n| all.contains(n));
        if wider.len() <= nodes.len() {
            return Ok((best, Some(json!({"layers": layers, "reason": "no more nodes"}))));
        }
        nodes = wider;
    }
}

fn untangle(s: &mut Session, p: &Value) -> Result<Value> {
    let iterations = match p.get("iterations").filter(|v| !v.is_null()) {
        None => MAX_ITERATIONS,
        Some(v) => v
            .as_u64()
            .and_then(|i| usize::try_from(i).ok())
            .filter(|i| (1..=MAX_ITERATIONS).contains(i))
            .ok_or_else(|| EngineError::param("iterations", ProblemKind::NotInRange { min: 1.0, max: MAX_ITERATIONS as f64 }))?,
    };
    let all = region(&s.model, p)?;
    let Some(before) = inverted(&s.model, &all, &BTreeMap::new())? else {
        return Err(EngineError::Params("no solid elements to untangle: shell and beam meshes are not supported yet".into()));
    };
    refuse_shells(&s.model, &all)?;
    let (best, stopped) = if before.is_empty() {
        (None, None)
    } else {
        reach_out(s, &all, &before, iterations, MAX_TRIED, &|m, nodes| relax::uniform_weights(m, nodes, 1.0))?
    };
    let (r, after) = best.unwrap_or_default();
    for (n, x) in &r.positions {
        s.model.set_node(*n, *x)?;
    }
    let summary = match (before.len(), after.len()) {
        (0, _) => "no inverted solid elements".to_string(),
        (n, 0) => format!("repaired all {n} inverted elements"),
        (n, left) => format!("{left} of {n} inverted elements are left"),
    };
    Ok(json!({
        "inverted": {"before": before.len(), "after": after.len()},
        "remaining": after.iter().take(LISTED).collect::<Vec<_>>(),
        "stopped": stopped,
        "moved": r.moved,
        "max_displacement": r.max_displacement,
        "before": (!before.is_empty()).then(|| quality_json(&r.before)),
        "after": (!before.is_empty()).then(|| quality_json(&r.after)),
        "summary": summary,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cube of 4 × 4 × 4 hex8, 40 mm wide, and its node nearest the centre.
    fn cube() -> (Session, u32) {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "mesh.block", "params": {"body": "Cube", "kind": "hex8", "corners": [[0,0,0],[40,0,0],[40,40,0],[0,40,0],[0,0,40],[40,0,40],[40,40,40],[0,40,40]], "divisions": [4,4,4]}}
        ]))
        .unwrap();
        let far = |x: &[f64; 3]| x.iter().map(|c| (c - 0.02).powi(2)).sum::<f64>();
        let centre = s.model.nodes().iter().min_by(|a, b| far(&a.1.xyz).total_cmp(&far(&b.1.xyz))).map(|(l, _)| *l).unwrap();
        (s, centre)
    }

    /// Put `node` off its place by `by` metres along each axis.
    fn push(s: &mut Session, node: u32, by: f64) {
        let p = s.model.node(node).unwrap().xyz;
        s.model.set_node(node, p.map(|c| c + by)).unwrap();
    }

    fn worst(s: &Session) -> f64 {
        let quality = |e: &fieldcraft_model::Element| {
            let xyz: Vec<[f64; 3]> = e.nodes.iter().map(|n| s.model.node(*n).unwrap().xyz).collect();
            fieldcraft_mesh::quality::element_quality(e.kind, &xyz).unwrap().get(fieldcraft_mesh::quality::Metric::ScaledJacobian).unwrap()
        };
        s.model.elements().values().map(quality).fold(f64::INFINITY, f64::min)
    }

    /// The skin of the cube, which has no design behind it.
    fn skin(s: &Session) -> Vec<[f64; 3]> {
        let on = |c: &f64| c.abs() < 1e-9 || (c - 0.04).abs() < 1e-9;
        s.model.nodes().values().map(|n| n.xyz).filter(|x| x.iter().any(on)).collect()
    }

    #[test]
    fn smoothing_a_mesh_lifts_its_worst_element() {
        let (mut s, centre) = cube();
        push(&mut s, centre, 0.004);
        let (before, held) = (worst(&s), skin(&s));
        let r = s.execute("mesh.smooth", &json!({"iterations": 20})).unwrap();
        assert!(worst(&s) > before + 0.05, "{before} to {}: {r}", worst(&s));
        assert!(r["moved"].as_u64().unwrap() > 0 && r["field"] == "Relax1", "{r}");
        assert_eq!(skin(&s), held, "the skin is held");
        s.execute("edit.undo", &json!({})).unwrap();
        assert!((worst(&s) - before).abs() < 1e-12, "one undo step");
    }

    #[test]
    fn untangling_turns_inverted_elements_back() {
        let (mut s, centre) = cube();
        let clean = s.execute("mesh.untangle", &json!({})).unwrap();
        assert_eq!((clean["inverted"]["before"].as_u64(), clean["moved"].as_u64()), (Some(0), Some(0)), "{clean}");
        push(&mut s, centre, 0.012);
        assert!(worst(&s) < 0.0);
        let held = skin(&s);
        let r = s.execute("mesh.untangle", &json!({"bodies": ["Cube"]})).unwrap();
        assert!(r["inverted"]["before"].as_u64().unwrap() > 0, "{r}");
        assert_eq!((r["inverted"]["after"].as_u64(), r["remaining"].clone()), (Some(0), json!([])), "{r}");
        assert!(r["stopped"].is_null(), "{r}");
        assert!(worst(&s) > 0.0 && r["max_displacement"].as_f64().unwrap() > 1.0, "in millimetres: {r}");
        assert_eq!(skin(&s), held);
    }

    /// A corner of the held skin pushed through its element cannot be repaired: the search ends with the
    /// whole mesh, or where the nodes are too many, and the reply says which.
    #[test]
    fn what_stays_inverted_says_why_the_search_ended() {
        let (mut s, _) = cube();
        let corner = s.model.nodes().iter().find(|(_, n)| n.xyz.iter().all(|c| c.abs() < 1e-9)).map(|(l, _)| *l).unwrap();
        push(&mut s, corner, 0.02);
        let all = region(&s.model, &json!({})).unwrap();
        let before = inverted(&s.model, &all, &BTreeMap::new()).unwrap().unwrap();
        // The corner is of one element: its eight nodes are the first try.
        let capped = |m: &Model, nodes: &BTreeSet<u32>| {
            if nodes.len() > 8 { Err(fieldcraft_mesh::Error::Limit("eight nodes".into())) } else { relax::uniform_weights(m, nodes, 1.0) }
        };
        let (best, stopped) = reach_out(&s, &all, &before, 5, MAX_TRIED, &capped).unwrap();
        assert!(best.is_some_and(|b| !b.1.is_empty()));
        assert_eq!(stopped, Some(json!({"layers": 1, "reason": "node cap"})));
        // Eight nodes, then the 27 of the eight elements round the corner's.
        let (best, stopped) = reach_out(&s, &all, &before, 5, 34, &|m, nodes| relax::uniform_weights(m, nodes, 1.0)).unwrap();
        assert!(best.is_some_and(|b| !b.1.is_empty()));
        assert_eq!(stopped, Some(json!({"layers": 1, "reason": "work cap"})));
        // One layer of the 4 × 4 × 4 elements after another, from the corner's.
        let r = s.execute("mesh.untangle", &json!({"iterations": 5})).unwrap();
        assert!(r["inverted"]["after"].as_u64().unwrap() > 0, "{r}");
        assert_eq!(r["stopped"], json!({"layers": 4, "reason": "no more nodes"}), "{r}");
    }

    /// A field kept with `reapply` is not applied twice to a mesh that another body's mesh leaves alone; a
    /// field of a body reaches the mesh of its cells.
    #[test]
    fn a_kept_field_is_applied_to_remeshed_cells_only() {
        let block = |body: &str, x: f64| {
            json!({"body": body, "kind": "hex8", "divisions": [4,4,4], "corners":
                [[x,0,0],[x+40.0,0,0],[x+40.0,40,0],[x,40,0],[x,0,40],[x+40.0,0,40],[x+40.0,40,40],[x,40,40]]})
        };
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute("mesh.block", &block("Cube/a", 0.0)).unwrap();
        let near = |n: &fieldcraft_model::Node| n.xyz.iter().map(|c| (c - 0.02).powi(2)).sum::<f64>();
        let centre = s.model.nodes().iter().min_by(|a, b| near(a.1).total_cmp(&near(b.1))).map(|(l, _)| *l).unwrap();
        push(&mut s, centre, 0.004);
        let r = s.execute("mesh.smooth", &json!({"bodies": ["Cube"], "iterations": 20, "reapply": true})).unwrap();
        assert_eq!(r["field"], "Relax1", "{r}");
        let smoothed = s.model.nodes().clone();
        let r = s.execute("mesh.block", &block("Far", 100.0)).unwrap();
        assert_eq!(r["relaxations_applied"][0]["moved"], 0, "{r}");
        assert!(smoothed.iter().all(|(l, n)| s.model.node(*l) == Some(n)), "the smoothed mesh is left alone");
        let r = s.execute("mesh.node.relax.apply", &json!({"field": "Relax1", "polish": 0})).unwrap();
        assert!(r["moved"].as_u64().unwrap() > 0, "{r}");
    }

    #[test]
    fn a_shell_mesh_is_refused() {
        let mut s = Session::default();
        s.execute("mesh.block", &json!({"body": "Plate", "kind": "quad4", "corners": [[0,0,0],[1,0,0],[1,1,0],[0,1,0]], "divisions": [2,2]}))
            .unwrap();
        let e = s.execute("mesh.untangle", &json!({})).unwrap_err();
        assert!(e.to_string().contains("no solid elements"), "{e}");
        // By its elements, whether a body is known to be a surface or not.
        assert!(s.execute("mesh.smooth", &json!({})).unwrap_err().to_string().contains("shell mesh"));
        let mut s = Session::default();
        for (label, xyz) in [(1, [0, 0, 0]), (2, [1, 0, 0]), (3, [1, 1, 0]), (4, [0, 1, 0])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]})).unwrap();
        assert!(s.execute("mesh.smooth", &json!({})).unwrap_err().to_string().contains("shell mesh"));
    }

    /// Shells beside the solids are refused as a shell mesh is.
    #[test]
    fn a_solid_mesh_with_shells_is_refused() {
        let (mut s, _) = cube();
        let face: Vec<u32> = s.model.elements().values().next().unwrap().nodes[..4].to_vec();
        s.execute("mesh.element.add", &json!({"label": 1000, "kind": "quad4", "nodes": face})).unwrap();
        for id in ["mesh.smooth", "mesh.untangle"] {
            let e = s.execute(id, &json!({})).unwrap_err().to_string();
            assert!(e.contains("element 1000"), "{id}: {e}");
        }
    }

    /// The kept field holds pyramids, and gives their moved apex its displacement.
    #[test]
    fn a_pyramid_mesh_keeps_its_field() {
        let mut s = Session::default();
        let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        for (label, xyz) in (1..).zip(corners) {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.node.add", &json!({"label": 9, "xyz": [0.7, 0.6, 0.6]})).unwrap();
        // The cube's faces, each seen from inside turning left.
        for (label, [a, b, c, d]) in (1..).zip([[1, 2, 3, 4], [8, 7, 6, 5], [5, 6, 2, 1], [4, 3, 7, 8], [1, 4, 8, 5], [2, 6, 7, 3]]) {
            s.execute("mesh.element.add", &json!({"label": label, "kind": "pyramid5", "nodes": [a, b, c, d, 9]})).unwrap();
        }
        let from = s.model.node(9).unwrap().xyz;
        let r = s.execute("mesh.smooth", &json!({})).unwrap();
        assert!(r["moved"] == 1 && r["field"] == "Relax1", "{r}");
        let to = s.model.node(9).unwrap().xyz;
        let cells = &s.model.relaxation("Relax1").unwrap().cells;
        assert_eq!(cells.len(), 6);
        let near = |at: [f64; 3], want: f64| {
            let d = relax::field_displacement(cells, at).unwrap();
            (0..3).all(|k| (d[k] - want * (to[k] - from[k])).abs() < 1e-9)
        };
        // The apex moves as it did, a point halfway to it from a corner by half of that, the corner not.
        let halfway = from.map(|c| 0.5 * c);
        assert!(near(from, 1.0) && near(halfway, 0.5) && near([0.0; 3], 0.0));
    }

    #[test]
    fn hostile_params_are_refused() {
        let (mut s, _) = cube();
        for (id, p) in [
            ("mesh.smooth", json!({"iterations": 0})),
            ("mesh.smooth", json!({"iterations": 1_000_000})),
            ("mesh.smooth", json!({"strength": 0})),
            ("mesh.smooth", json!({"strength": 2})),
            ("mesh.smooth", json!({"bodies": ["Nope"]})),
            ("mesh.untangle", json!({"iterations": 101})),
            ("mesh.untangle", json!({"iterations": -1})),
            ("mesh.untangle", json!({"bodies": "Cube"})),
        ] {
            let e = s.execute(id, &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
        }
    }
}
