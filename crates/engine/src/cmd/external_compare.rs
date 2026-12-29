//! `results.external.compare`: whether an imported displacement field is that of a solved step, node
//! by node. The nodes are matched by an array of node labels, never by the nearest point, and the
//! match is checked before the displacements are: every label once, at the node's place, and the same
//! elements between them.

use std::collections::BTreeMap;

use fieldcraft_io::external::{Field as Array, Frame};
use fieldcraft_model::Model;
use fieldcraft_model::units::{Quantity, Unit};
use serde_json::{Value, json};

use super::difference::scaled;
use super::path::{current_result, pick};
use super::req;
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, displacements, shown_all, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most labels one list of the reply names; each has its full count.
const MAX_LISTED: usize = 100;

pub const COMPARE: CommandSpec = CommandSpec {
    id: "results.external.compare",
    label: "Compare Imported Displacements",
    params: r#"{"step"?: "Load", "frame"?: 3 (a stored frame; default the final state), "external_frame"?: 0 (default the imported frame on view), "labels": "node_id" (the imported point array of node labels), "displacement": "u" (the imported point array, three components in the unit given at import), "basis": "global" (your statement that those components are along the model's global axes: the file does not say), "tolerance": 0.001 (largest difference of a displacement component), "position_tolerance": 0.001 (largest distance between a node and its imported point)} — checks, without changing anything, that the imported displacements are those of a solved step. Nodes are matched by label only, then their places and the elements between them are checked, then the displacements are subtracted (imported less solved). `agrees` is true only when every node of the step is imported once at its place, the cells are the elements, and no component differs by more than `tolerance`; `problems` names what is not so. Replies `nodes` (`compared`, and the `missing`, `unknown`, `duplicate`, `misplaced` and `different` labels: a `count` and the first 100), `cells` (`matched`, the `missing` elements and the `extra` cell indices), `largest` (the node with the largest difference) and `component_max`. Agreement of two solvers says nothing about either's agreement with theory."#,
    form: Some(super::forms::EXTERNAL_COMPARE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::ExternalResults],
    run: compare,
};

/// The length of a vector, scaled so that components near the float limits neither underflow nor overflow.
fn magnitude(v: [f64; 3]) -> f64 {
    libm::hypot(libm::hypot(v[0], v[1]), v[2])
}

/// A length above zero.
fn length(p: &Value, key: &str) -> Result<f64> {
    let v: f64 = req(p, key)?;
    if v.is_finite() && v > 0.0 { Ok(v) } else { Err(EngineError::invalid(key, "must be a length above zero")) }
}

/// The labels in `v`: how many, and the first of them.
fn list(v: &[u32]) -> Value {
    json!({"count": v.len(), "labels": v.get(..MAX_LISTED).unwrap_or(v)})
}

/// The imported point array `name`, which must have `components`.
fn array<'a>(frame: &'a Frame, key: &str, name: &str, components: u8) -> Result<&'a Array> {
    let a = frame.point_data.get(name).ok_or_else(|| {
        let names: Vec<&str> = frame.point_data.keys().map(String::as_str).take(20).collect();
        EngineError::invalid(key, format!("the imported frame has no point array `{name}`; it has: {}", names.join(", ")))
    })?;
    if a.components != components {
        return Err(EngineError::invalid(key, format!("the point array `{name}` has {} component(s), not {components}", a.components)));
    }
    Ok(a)
}

/// The node label of every point; `None` where the value is not one.
fn point_labels(a: &Array) -> Vec<Option<u32>> {
    a.values.iter().map(|v| (v.fract() == 0.0 && (1.0..=f64::from(u32::MAX)).contains(v)).then_some(*v as u32)).collect()
}

/// The elements of the model against the cells of the import, each as its cell type and its nodes
/// in label order.
struct Cells {
    matched: usize,
    missing: Vec<u32>,
    extra: Vec<u32>,
}

fn cells(model: &Model, frame: &Frame, labels: &[Option<u32>]) -> Cells {
    let key = |kind: u8, mut nodes: Vec<u32>| {
        nodes.sort_unstable();
        (kind, nodes)
    };
    // The cells at each key, last first, so that they are taken in order.
    let mut imported: BTreeMap<(u8, Vec<u32>), Vec<u32>> = BTreeMap::new();
    for (i, c) in frame.grid.cells.iter().enumerate().rev() {
        // No node has label 0: a cell on a point without a label matches no element.
        let nodes = c.points.iter().map(|p| labels.get(*p as usize).copied().flatten().unwrap_or(0)).collect();
        imported.entry(key(c.vtk_type, nodes)).or_default().push(u32::try_from(i).unwrap_or(u32::MAX));
    }
    let (mut matched, mut missing) = (0, Vec::new());
    for (label, e) in model.elements() {
        match imported.get_mut(&key(fieldcraft_io::vtk::cell_type(e.kind), e.nodes.clone())).and_then(Vec::pop) {
            Some(_) => matched += 1,
            None => missing.push(*label),
        }
    }
    let mut extra: Vec<u32> = imported.into_values().flatten().collect();
    extra.sort_unstable();
    Cells { matched, missing, extra }
}

fn compare(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let (labels, displacement): (String, String) = (req(p, "labels")?, req(p, "displacement")?);
    let basis: String = req(p, "basis")?;
    if basis != "global" {
        return Err(EngineError::invalid("basis", "only displacements along the global axes (\"global\") can be compared"));
    }
    let (tolerance, position_tolerance) = (length(p, "tolerance")?, length(p, "position_tolerance")?);

    let step = step_for(s, p, Want::Any)?;
    let result = current_result(s, &step)?;
    scaled(&step, &result)?;
    if let Kind::Harmonic(_) = result.kind() {
        return Err(EngineError::invalid(
            "step",
            format!("step `{step}` is harmonic: its displacements are complex, and only real ones are compared"),
        ));
    }
    let state = pick(&s.model, &result, Field::Displacement, p)?;
    let solved = displacements(&result, state)?;

    let series = s.external_results().ok_or_else(|| EngineError::Params("import a VTU or PVD result first".into()))?;
    let index = super::opt::<usize>(p, "external_frame")?.unwrap_or_else(|| s.external_view.as_ref().map_or(0, |v| v.frame));
    let frame = series.frames.get(index).ok_or_else(|| EngineError::invalid("external_frame", "outside the imported time series"))?;
    let labels = point_labels(array(frame, "labels", &labels, 1)?);
    let imported = array(frame, "displacement", &displacement, 3)?;
    let unit = frame.displacement_unit.as_ref();
    let metres = |v: f64| unit.map_or(Ok(v), |u| Quantity::Length.to_si(v, u)).unwrap_or(f64::NAN);

    // Each node's number of imported points; the points are compared in file order, all of them.
    let nodes = result.nodes();
    let mut seen = vec![0u32; nodes.len()];
    let (mut unlabelled, mut compared) = (0usize, 0usize);
    let (mut unknown, mut misplaced, mut different) = (Vec::new(), Vec::new(), Vec::new());
    let mut component_max = [0.0f64; 3];
    let mut largest: Option<(f64, u32, [f64; 3], [f64; 3])> = None;
    for ((label, xyz), u) in labels.iter().zip(&frame.grid.points).zip(imported.values.as_chunks::<3>().0) {
        let Some(label) = *label else {
            unlabelled += 1;
            continue;
        };
        let place = s.model.node(label).map(|n| n.xyz);
        let (Some(at), Some(place)) = (nodes.binary_search(&label).ok(), place) else {
            unknown.push(label);
            continue;
        };
        let Some(want) = solved.get(at) else { continue };
        if let Some(n) = seen.get_mut(at) {
            *n += 1;
        }
        compared += 1;
        let distance = magnitude(fieldcraft_fem::frame::sub(*xyz, place));
        // A value that is no number is never within a tolerance.
        let within = |d: f64, limit: f64| d <= limit;
        if !within(distance, position_tolerance) {
            misplaced.push(label);
        }
        let u = u.map(metres);
        let d = fieldcraft_fem::frame::sub(u, *want);
        if !d.iter().all(|d| within(d.abs(), tolerance)) {
            different.push(label);
        }
        for (m, d) in component_max.iter_mut().zip(d) {
            *m = m.max(d.abs());
        }
        // Of equal differences, the lowest label.
        // A NaN difference (a conversion that overflowed) is never the largest: it stays in `different`.
        let size = magnitude(d);
        if !size.is_nan() && largest.is_none_or(|(most, first, ..)| size > most || (size == most && label < first)) {
            largest = Some((size, label, u, *want));
        }
    }
    let with = |wanted: fn(u32) -> bool| nodes.iter().zip(&seen).filter(|(_, n)| wanted(**n)).map(|(l, _)| *l).collect::<Vec<u32>>();
    let (missing, duplicate) = (with(|n| n == 0), with(|n| n > 1));
    for v in [&mut unknown, &mut misplaced, &mut different] {
        v.sort_unstable();
        v.dedup();
    }
    let cells = cells(&s.model, frame, &labels);

    let problems: Vec<&str> = [
        (unlabelled > 0, "points_without_a_label"),
        (!missing.is_empty(), "missing_nodes"),
        (!unknown.is_empty(), "unknown_nodes"),
        (!duplicate.is_empty(), "duplicate_nodes"),
        (!misplaced.is_empty(), "misplaced_nodes"),
        (!cells.missing.is_empty(), "missing_cells"),
        (!cells.extra.is_empty(), "extra_cells"),
        (!different.is_empty(), "different_displacements"),
    ]
    .into_iter()
    .filter_map(|(found, name)| found.then_some(name))
    .collect();
    let lengths = |v: [f64; 3]| shown_all(Quantity::Length, v, s.units());
    let [tolerance, position_tolerance] = shown_all(Quantity::Length, [tolerance, position_tolerance], s.units());
    Ok(json!({
        "step": step,
        "frame": state.frame,
        "external_frame": index,
        "external_time": frame.time,
        "external_unit": unit.map_or("m", Unit::symbol),
        "basis": basis,
        "agrees": problems.is_empty() && compared > 0,
        "problems": problems,
        "nodes": {
            "in_step": nodes.len(),
            "imported": labels.len(),
            "compared": compared,
            "without_label": unlabelled,
            "missing": list(&missing),
            "unknown": list(&unknown),
            "duplicate": list(&duplicate),
            "misplaced": list(&misplaced),
            "different": list(&different),
        },
        "cells": {"matched": cells.matched, "missing": list(&cells.missing), "extra": list(&cells.extra)},
        "largest": largest.map(|(_, label, u, want)| json!({
            "node": label,
            "difference": lengths(fieldcraft_fem::frame::sub(u, want)),
            "imported": lengths(u),
            "solved": lengths(want),
        })),
        "component_max": lengths(component_max),
        "tolerance": tolerance,
        "position_tolerance": position_tolerance,
        "units": {"length": unit_of(Quantity::Length, s.units())},
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// #1980: two tetrahedra on nodes 11, 71, 97, 503 and 904, held but for node 503, which is
    /// moved by 0.003 mm along Z (nothing else moves: the node's shape function is z/h).
    fn tets() -> Session {
        let mut s = Session::default();
        let places = [(11, [0, 0, 0]), (71, [10, 0, 0]), (97, [0, 10, 0]), (503, [0, 0, 10]), (904, [0, 0, -10])];
        let mut script: Vec<Value> =
            places.iter().map(|(label, xyz)| json!({"command": "mesh.node.add", "params": {"label": label, "xyz": xyz}})).collect();
        script.extend([
            json!({"command": "mesh.element.add", "params": {"label": 1, "kind": "tet4", "nodes": [11, 71, 97, 503]}}),
            json!({"command": "mesh.element.add", "params": {"label": 2, "kind": "tet4", "nodes": [11, 97, 71, 904]}}),
            json!({"command": "model.set.create", "params": {"name": "all", "elements": [1, 2]}}),
            json!({"command": "model.set.create", "params": {"name": "held", "nodes": [11, 71, 97, 904]}}),
            json!({"command": "model.set.create", "params": {"name": "tip", "nodes": [503]}}),
            json!({"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1}}),
            json!({"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Mat", "kind": {"type": "solid"}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "hold", "type": "fixed", "target": {"set": "held"}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "move", "type": "displacement", "target": {"set": "tip"}, "values": [null, null, 0.003, null, null, null]}}),
            json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["hold", "move"]}}),
            json!({"command": "solve.static", "params": {"step": "Load"}}),
        ]);
        s.run_script(&Value::Array(script)).unwrap();
        s
    }

    /// The import, in metres and in another order: `(label, place, displacement along Z)` per
    /// point and the labels of each cell.
    type Point = (u32, [f64; 3], f64);

    fn grid() -> (Vec<Point>, Vec<[u32; 4]>) {
        let points = vec![
            (904, [0.0, 0.0, -0.01], 0.0),
            (503, [0.0, 0.0, 0.01], 0.000003),
            (97, [0.0, 0.01, 0.0], 0.0),
            (11, [0.0, 0.0, 0.0], 0.0),
            (71, [0.01, 0.0, 0.0], 0.0),
        ];
        (points, vec![[11, 97, 71, 904], [11, 71, 97, 503]])
    }

    fn import(s: &mut Session, points: &[Point], cells: &[[u32; 4]]) {
        use fieldcraft_io::external::{Cell, Grid, Series};
        let at = |l: &u32| u32::try_from(points.iter().position(|p| p.0 == *l).unwrap()).unwrap();
        let array = |components: u8, values: Vec<f64>| Array { components, values };
        let frame = Frame {
            time: 0.0,
            displacement_unit: None,
            grid: Grid {
                points: points.iter().map(|p| p.1).collect(),
                cells: cells.iter().map(|c| Cell { vtk_type: 10, points: c.iter().map(at).collect() }).collect(),
            },
            point_data: [
                ("id".to_string(), array(1, points.iter().map(|p| f64::from(p.0)).collect())),
                ("u".to_string(), array(3, points.iter().flat_map(|p| [0.0, 0.0, p.2]).collect())),
            ]
            .into(),
            cell_data: BTreeMap::new(),
        };
        s.set_external_results(Series { frames: vec![frame] }).unwrap();
    }

    fn params() -> Value {
        json!({"step": "Load", "labels": "id", "displacement": "u", "basis": "global", "tolerance": "0.01 um", "position_tolerance": "1 um"})
    }

    #[test]
    fn a_reordered_grid_in_metres_agrees_and_a_micrometre_does_not() {
        let mut s = tets();
        let (mut points, cells) = grid();
        import(&mut s, &points, &cells);
        let journal = s.journal.len();
        let r = s.execute(COMPARE.id, &params()).unwrap();
        assert_eq!((&r["agrees"], &r["problems"]), (&json!(true), &json!([])), "{r}");
        assert_eq!((&r["nodes"]["compared"], &r["cells"]["matched"]), (&json!(5), &json!(2)), "{r}");
        assert!(r["component_max"][2].as_f64().unwrap() < 1e-9, "{r}");
        assert_eq!(s.journal.len(), journal, "a query");

        points[1].2 += 1e-6;
        import(&mut s, &points, &cells);
        let r = s.execute(COMPARE.id, &params()).unwrap();
        assert_eq!((&r["agrees"], &r["problems"]), (&json!(false), &json!(["different_displacements"])), "{r}");
        assert_eq!((&r["largest"]["node"], &r["nodes"]["different"]["labels"]), (&json!(503), &json!([503])), "{r}");
        assert!((r["largest"]["difference"][2].as_f64().unwrap() - 0.001).abs() < 1e-9, "{r}");
        assert_eq!(r["units"]["length"], "mm");
    }

    #[test]
    fn a_match_that_is_not_one_to_one_never_agrees() {
        let mut s = tets();
        let (points, cells) = grid();
        let mut check = |points: &[Point], cells: &[[u32; 4]], problems: Value| {
            import(&mut s, points, cells);
            let r = s.execute(COMPARE.id, &params()).unwrap();
            assert_eq!((&r["agrees"], &r["problems"]), (&json!(false), &problems), "{r}");
            r
        };
        // A label twice: the point is also in the wrong place, and its cell is no element.
        let mut twice = points.clone();
        twice[0].0 = 11;
        let r = check(&twice, &[[11, 97, 71, 503]], json!(["missing_nodes", "duplicate_nodes", "misplaced_nodes", "missing_cells"]));
        assert_eq!((&r["nodes"]["duplicate"]["labels"], &r["nodes"]["missing"]["labels"]), (&json!([11]), &json!([904])));
        // One connection changed.
        let r = check(&points, &[[11, 97, 503, 904], cells[1]], json!(["missing_cells", "extra_cells"]));
        assert_eq!((&r["cells"]["missing"]["labels"], &r["cells"]["extra"]["labels"]), (&json!([2]), &json!([0])));
        // A node dropped, an unknown one, one that is no label, and one out of place.
        check(&points[1..], &cells[1..], json!(["missing_nodes", "missing_cells"]));
        let mut other = points.clone();
        other[0].0 = 905;
        check(&other, &cells[1..], json!(["missing_nodes", "unknown_nodes", "missing_cells"]));
        other[0].0 = 0;
        check(&other, &cells[1..], json!(["points_without_a_label", "missing_nodes", "missing_cells"]));
        let mut moved = points.clone();
        moved[4].1[0] += 1e-5;
        check(&moved, &cells, json!(["misplaced_nodes"]));
    }

    #[test]
    fn what_cannot_be_compared_is_refused() {
        let mut s = tets();
        assert!(s.execute(COMPARE.id, &params()).is_err(), "nothing imported");
        let (points, cells) = grid();
        import(&mut s, &points, &cells);
        for (key, value) in [
            ("basis", json!(null)),
            ("basis", json!("cylindrical")),
            ("labels", json!("u")),
            ("labels", json!("nope")),
            ("displacement", json!("id")),
            ("tolerance", json!(0)),
            ("tolerance", json!(-1)),
            ("position_tolerance", json!(null)),
            ("external_frame", json!(1)),
            ("frame", json!(0)),
            ("step", json!("Nope")),
        ] {
            let mut p = params();
            p[key] = value;
            assert!(s.execute(COMPARE.id, &p).is_err(), "{p}");
        }
        // A changed model makes the result stale.
        s.execute(
            "model.boundary_condition.edit",
            &json!({"name": "move", "type": "displacement", "target": {"set": "tip"}, "values": [null, null, 0.004, null, null, null]}),
        )
        .unwrap();
        assert!(s.execute(COMPARE.id, &params()).is_err());
    }
}
