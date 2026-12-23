//! `results.free_body`: free-body resultant force and moment across a cut plane or mortar tie
//! of a solved static step.

use serde_json::{Value, json};

use super::opt;
use super::path::current_result;
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};
use fieldcraft_solver::{CutScope, cut_forces, tie_forces};

pub const FREE_BODY: CommandSpec = CommandSpec {
    id: "results.free_body",
    label: "Free Body",
    params: concat!(
        r#"{"step"?: "Load", "plane": "x" | "y" | "z", "at"?: 5.0, "flip"?: false, "body"?: "Body1", "set"?: "Beam", "about"?: [x, y, z], "side"?: "negative" | "positive"} | "#,
        r#"{"origin": [x, y, z], "normal": [nx, ny, nz], …} | {"datum": "Mid", …} | {"tie": "Weld", "about"?: [x, y, z], "side"?: "secondary" | "main"}"#,
        " — resultant internal force and moment across a cut plane or mortar tie of a solved linear static (or coupled temperature–displacement) step, summed from element internal nodal forces at the shared interface nodes. For a cut plane, elements are partitioned into `negative` and `positive` sides by their centroid relative to the plane `(origin, normal)` (elements crossing the plane go to one side), and the resultant is summed along the shared element boundary nodes between the two sides rather than interpolated on the geometric plane itself (`interface_center` reports that boundary centroid). `about` defaults to the centroid of those cut boundary nodes (or of the participating secondary tie nodes) and is always returned. For a cut plane, `side` defaults to `negative` (outward normal `+normal`, positive in tension along `+normal`); for a `tie`, `side` defaults to `secondary`. Both sides and their `sum` are returned. Optional `body` or `set` restricts a cut to those elements. Refuses empty cuts, axisymmetric elements/models, nonlinear static steps, grid solves, and stale results. A query: not journalled"
    ),
    form: Some(super::forms::RESULTS_FREE_BODY),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run: free_body,
};

fn finite_triple(p: &Value, key: &str) -> Result<Option<[f64; 3]>> {
    let Some(v) = p.get(key).filter(|v| !v.is_null()) else {
        return Ok(None);
    };
    let a: [f64; 3] = serde_json::from_value(v.clone()).map_err(|_| EngineError::param(key, ProblemKind::NotAVector { len: 3 }))?;
    if a.iter().any(|x| !x.is_finite() || x.abs() > crate::view::MAX_SECTION) {
        return Err(EngineError::invalid(key, format!("must be finite numbers within ±{}", crate::view::MAX_SECTION)));
    }
    Ok(Some(a))
}

fn scoped_bounds(s: &Session, body: Option<&str>, set: Option<&str>) -> Result<Option<([f64; 3], [f64; 3])>> {
    let labels: Option<Vec<u32>> = match (body, set) {
        (Some(name), None) => Some(s.model.body_elements(name)),
        (None, Some(name)) => Some(s.model.resolve_set(name)?.elements),
        (None, None) => None,
        (Some(_), Some(_)) => return Err(EngineError::invalid("set", "give either `body` or `set`, not both")),
    };
    let (mut min, mut max) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut any = false;
    let mut visit = |el: &fieldcraft_model::Element| {
        for &n in &el.nodes {
            if let Some(node) = s.model.node(n) {
                any = true;
                for c in 0..3 {
                    min[c] = min[c].min(node.xyz[c]);
                    max[c] = max[c].max(node.xyz[c]);
                }
            }
        }
    };
    match labels {
        Some(list) => {
            for label in list {
                if let Some(el) = s.model.element(label) {
                    visit(el);
                }
            }
        }
        None => {
            for el in s.model.elements().values() {
                visit(el);
            }
        }
    }
    Ok(any.then_some((min, max)))
}

fn free_body(s: &mut Session, p: &Value) -> Result<Value> {
    let obj = p.as_object().ok_or_else(|| EngineError::Params("expected an object of parameters".into()))?;
    if let Some(k) = obj
        .keys()
        .find(|k| !matches!(k.as_str(), "step" | "plane" | "at" | "flip" | "origin" | "normal" | "datum" | "tie" | "body" | "set" | "about" | "side"))
    {
        return Err(EngineError::Params(format!(
            "unknown field `{}` (step, plane, at, flip, origin, normal, datum, tie, body, set, about, side)",
            k.chars().take(40).collect::<String>()
        )));
    }

    let step = step_for(s, p, Want::Mesh("results.free_body"))?;
    let result = current_result(s, &step)?;
    let Kind::Static(static_res) = result.kind() else {
        return Err(EngineError::invalid("step", format!("step `{step}` is not a static step: free-body forces are for static steps only")));
    };
    if static_res.nonlinear.is_some() {
        return Err(EngineError::invalid("step", "not supported yet: free-body forces for nonlinear static steps"));
    }

    let body = opt::<String>(p, "body")?;
    let set = opt::<String>(p, "set")?;
    if body.is_some() && set.is_some() {
        return Err(EngineError::invalid("set", "give either `body` or `set`, not both"));
    }
    if let Some(name) = body.as_deref() {
        let in_design = s.design.as_deref().is_some_and(|d| d.body(name).is_some());
        let has_elems = !s.model.body_elements(name).is_empty();
        if !in_design && !has_elems {
            return Err(EngineError::invalid("body", format!("no body `{name}`")));
        }
        if !has_elems {
            return Err(EngineError::invalid("body", format!("body `{name}` has no mesh elements")));
        }
    }
    if let Some(name) = set.as_deref()
        && s.model.set(name).is_none()
    {
        return Err(EngineError::invalid("set", format!("no set `{name}`")));
    }

    let plane_axis = p.get("plane").filter(|v| !v.is_null());
    let origin_arg = finite_triple(p, "origin")?;
    let normal_arg = finite_triple(p, "normal")?;
    let datum_arg = opt::<String>(p, "datum")?;
    let tie_arg = opt::<String>(p, "tie")?;
    let at_arg = match p.get("at").filter(|v| !v.is_null()) {
        Some(v) => Some(
            v.as_f64()
                .filter(|x| x.is_finite() && x.abs() <= crate::view::MAX_SECTION)
                .ok_or_else(|| EngineError::invalid("at", format!("must be a finite number within ±{}", crate::view::MAX_SECTION)))?,
        ),
        None => None,
    };
    let flip = opt::<bool>(p, "flip")?.unwrap_or(false);
    let about = finite_triple(p, "about")?;
    let side_arg = opt::<String>(p, "side")?;

    let has_plane = plane_axis.is_some();
    let has_origin_normal = origin_arg.is_some() || normal_arg.is_some();
    let has_datum = datum_arg.is_some();
    let has_tie = tie_arg.is_some();
    let mode_count = usize::from(has_plane) + usize::from(has_origin_normal) + usize::from(has_datum) + usize::from(has_tie);
    if mode_count == 0 {
        return Err(EngineError::Params("give one of `plane` (x, y or z), `origin` and `normal`, `datum`, or `tie`".into()));
    }
    if mode_count > 1 {
        return Err(EngineError::Params("give only one of `plane`, `origin` and `normal`, `datum`, or `tie`".into()));
    }
    if at_arg.is_some() && !has_plane {
        return Err(EngineError::invalid("at", "is for `plane` (x, y or z)"));
    }

    if let Some(tie_name) = tie_arg {
        if flip {
            return Err(EngineError::invalid("flip", "`flip` reverses a cut plane, not a `tie`"));
        }
        if body.is_some() {
            return Err(EngineError::invalid("body", "cannot restrict a `tie` with `body`"));
        }
        if set.is_some() {
            return Err(EngineError::invalid("set", "cannot restrict a `tie` with `set`"));
        }
        if s.model.tie(&tie_name).is_none() {
            return Err(EngineError::invalid("tie", format!("no tie `{tie_name}`")));
        }
        let side = match side_arg.as_deref() {
            None | Some("secondary") => "secondary",
            Some("main") => "main",
            Some(_) => return Err(EngineError::invalid("side", "must be \"secondary\" or \"main\" for a `tie`")),
        };
        let t = tie_forces(&s.model, static_res, &tie_name, about)?;
        let chosen = if side == "main" { t.main } else { t.secondary };
        return Ok(json!({
            "step": step,
            "tie": t.tie,
            "about": t.about,
            "side": side,
            "force": chosen.force,
            "moment": chosen.moment,
            "secondary": {
                "nodes": t.secondary.nodes,
                "force": t.secondary.force,
                "moment": t.secondary.moment,
            },
            "main": {
                "nodes": t.main.nodes,
                "force": t.main.force,
                "moment": t.main.moment,
            },
            "sum": {
                "force": t.sum_force,
                "moment": t.sum_moment,
            },
            "warnings": t.warnings,
        }));
    }

    let (origin, normal) = if let Some(axis_val) = plane_axis {
        let axis_str = axis_val.as_str().ok_or_else(|| EngineError::invalid("plane", "must be x, y or z"))?;
        let axis = ["x", "y", "z"]
            .iter()
            .position(|a| a.eq_ignore_ascii_case(axis_str.trim()))
            .ok_or_else(|| EngineError::invalid("plane", "must be x, y or z"))?;
        let centre = match scoped_bounds(s, body.as_deref(), set.as_deref())? {
            Some((lo, hi)) => [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])],
            None => [0.0; 3],
        };
        let mut origin = centre;
        if let Some(along) = at_arg
            && let Some(c) = origin.get_mut(axis)
        {
            *c = along;
        }
        let mut normal = [0.0; 3];
        if let Some(c) = normal.get_mut(axis) {
            *c = if flip { -1.0 } else { 1.0 };
        }
        (origin, normal)
    } else if has_origin_normal {
        let origin = origin_arg.ok_or_else(|| EngineError::invalid("origin", "give `origin` together with `normal`"))?;
        let mut normal = normal_arg.ok_or_else(|| EngineError::invalid("normal", "give `normal` together with `origin`"))?;
        if flip {
            normal = normal.map(|c| -c);
        }
        (origin, normal)
    } else {
        let name = datum_arg.as_deref().unwrap_or_default();
        let d = s.model.usable_datum(name).map_err(|e| EngineError::invalid("datum", e.to_string()))?;
        let (origin, mut normal) =
            d.plane().ok_or_else(|| EngineError::invalid("datum", format!("datum `{name}` is a datum {}, not a plane", d.kind())))?;
        if flip {
            normal = normal.map(|c| -c);
        }
        (origin, normal)
    };

    let side = match side_arg.as_deref() {
        None | Some("negative") => "negative",
        Some("positive") => "positive",
        Some(_) => return Err(EngineError::invalid("side", "must be \"negative\" or \"positive\" for a cut plane")),
    };

    let scope = match (body.as_deref(), set.as_deref()) {
        (Some(name), None) => CutScope::Body(name),
        (None, Some(name)) => CutScope::Set(name),
        _ => CutScope::All,
    };

    let cut = cut_forces(&s.model, static_res, origin, normal, about, scope)?;
    let chosen = if side == "positive" { cut.positive } else { cut.negative };
    let mut reply = json!({
        "step": step,
        "plane": {
            "origin": cut.origin,
            "normal": cut.normal,
        },
        "interface_center": cut.interface_center,
        "about": cut.about,
        "side": side,
        "force": chosen.force,
        "moment": chosen.moment,
        "cut_nodes": cut.cut_nodes,
        "negative": {
            "elements": cut.negative.elements,
            "force": cut.negative.force,
            "moment": cut.negative.moment,
        },
        "positive": {
            "elements": cut.positive.elements,
            "force": cut.positive.force,
            "moment": cut.positive.moment,
        },
        "sum": {
            "force": cut.sum_force,
            "moment": cut.sum_moment,
        },
        "warnings": cut.warnings,
    });
    if let Some(name) = body {
        reply["body"] = json!(name);
    }
    if let Some(name) = set {
        reply["set"] = json!(name);
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    fn close(a: &[f64], b: &[f64], tol: f64) {
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            assert!((x - y).abs() <= tol, "index {i}: got {x}, expected {y} (tol {tol:.3e})");
        }
    }

    fn nums(v: &Value) -> Vec<f64> {
        v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
    }

    fn beam_session() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for i in 0..=4u32 {
            s.execute("mesh.node.add", &json!({"label": i + 1, "xyz": [250.0 * f64::from(i), 0.0, 0.0]})).unwrap();
        }
        for i in 1..=4u32 {
            s.execute("mesh.element.add", &json!({"label": i, "kind": "beam2", "nodes": [i, i + 1]})).unwrap();
        }
        s.run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}}},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1, 2, 3, 4]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [5]}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "all", "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20.0, "height": 40.0}, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0.0, 0.0, -100.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"},
                "boundary_conditions": ["clamp"], "loads": ["push"]}},
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s
    }

    #[test]
    fn free_body_units_and_cantilever_moments() {
        let mut s = beam_session();
        let journal = s.journal.len();
        // Cut at x = 400 mm (span = 1000 mm, tip force = -100 N; element 2 has centroid 375 < 400 so
        // the cut interface is at x = 500 mm, giving moment = +100 * 500 = +50_000 N·mm).
        let r = s.execute("results.free_body", &json!({"step": "Load", "plane": "x", "at": 400.0})).unwrap();
        assert_eq!(s.journal.len(), journal, "a query is not journalled");
        let about_x = r["about"][0].as_f64().unwrap();
        assert!((about_x - 500.0).abs() < 1e-9, "{r}");
        close(&nums(&r["force"]), &[0.0, 0.0, -100.0], 1e-8);
        close(&nums(&r["moment"]), &[0.0, 100.0 * (1000.0 - about_x), 0.0], 1e-6);
        close(&nums(&r["sum"]["force"]), &[0.0, 0.0, 0.0], 1e-9);
        close(&nums(&r["sum"]["moment"]), &[0.0, 0.0, 0.0], 1e-6);
        assert_eq!(r["units"]["length"], "mm");
        assert_eq!(r["units"]["force"], "N");
        assert_eq!(r["units"]["moment"], "N·mm");

        // Explicit `about` in mm: at [400, 0, 0], moment = +100 * (1000 - 400) = 60_000 N·mm.
        let r2 = s.execute("results.free_body", &json!({"plane": "x", "at": 400.0, "about": [400.0, 0.0, 0.0], "side": "positive"})).unwrap();
        assert_eq!(r2["about"], json!([400.0, 0.0, 0.0]));
        close(&nums(&r2["force"]), &[0.0, 0.0, 100.0], 1e-8);
        close(&nums(&r2["moment"]), &[0.0, -60_000.0, 0.0], 1e-5);
    }

    #[test]
    fn free_body_datum_and_hostile_params_are_checked() {
        let mut s = beam_session();
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 500.0}})).unwrap();
        let r = s.execute("results.free_body", &json!({"datum": "Mid"})).unwrap();
        close(&nums(&r["force"]), &[0.0, 0.0, -100.0], 1e-8);
        close(&nums(&r["moment"]), &[0.0, 50_000.0, 0.0], 1e-6);

        for bad in [
            json!({}),
            json!({"plane": "w"}),
            json!({"plane": "x", "at": 5000.0}),
            json!({"plane": "x", "datum": "Mid"}),
            json!({"origin": [500.0, 0.0, 0.0]}),
            json!({"origin": [500.0, 0.0, 0.0], "normal": [0.0, 0.0, 0.0]}),
            json!({"plane": "x", "body": "Nope"}),
            json!({"plane": "x", "set": "Nope"}),
            json!({"plane": "x", "body": "A", "set": "B"}),
            json!({"plane": "x", "side": "left"}),
            json!({"plane": "x", "about": [1.0, 2.0]}),
            json!({"datum": "Mid", "at": 100.0}),
        ] {
            assert!(s.execute("results.free_body", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn free_body_tie_units_and_hostile_params() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "mesh.block", "params": {"body": "Left", "kind": "hex8",
                "corners": [[0,0,0],[100,0,0],[100,20,0],[0,20,0],[0,0,20],[100,0,20],[100,20,20],[0,20,20]],
                "divisions": [1,1,1], "faces": {"6": "root", "4": "left_tie"}}},
            {"command": "mesh.block", "params": {"body": "Right", "kind": "hex8",
                "corners": [[100,0,0],[300,0,0],[300,20,0],[100,20,0],[100,0,20],[300,0,20],[300,20,20],[100,20,20]],
                "divisions": [2,2,2], "merge": 0, "faces": {"6": "right_tie", "4": "tip"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Left"}, {"body": "Right"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Left", "face": "root"}]}},
            {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Right", "face": "tip"}]}},
            {"command": "model.set.create", "params": {"name": "tie_sec", "geometry": [{"body": "Left", "face": "left_tie"}]}},
            {"command": "model.set.create", "params": {"name": "tie_main", "geometry": [{"body": "Right", "face": "right_tie"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "interaction.tie", "params": {"name": "Weld", "main": "tie_main", "secondary": "tie_sec"}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [50.0, 0.0, -100.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"},
                "boundary_conditions": ["clamp"], "loads": ["push"]}},
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();

        let r = s.execute("results.free_body", &json!({"tie": "Weld"})).unwrap();
        close(&nums(&r["about"]), &[100.0, 10.0, 10.0], 1e-9);
        close(&nums(&r["force"]), &[50.0, 0.0, -100.0], 1e-8);
        close(&nums(&r["moment"]), &[0.0, 20_000.0, 0.0], 1e-6);
        close(&nums(&r["main"]["force"]), &[-50.0, 0.0, 100.0], 1e-8);
        close(&nums(&r["sum"]["force"]), &[0.0, 0.0, 0.0], 1e-9);
        close(&nums(&r["sum"]["moment"]), &[0.0, 0.0, 0.0], 1e-6);
        assert_eq!(r["units"]["length"], "mm");
        assert_eq!(r["units"]["force"], "N");
        assert_eq!(r["units"]["moment"], "N·mm");

        let rm = s.execute("results.free_body", &json!({"tie": "Weld", "side": "main", "about": [0.0, 10.0, 10.0]})).unwrap();
        close(&nums(&rm["force"]), &[-50.0, 0.0, 100.0], 1e-8);
        close(&nums(&rm["moment"]), &[0.0, -30_000.0, 0.0], 1e-5);

        for bad in [
            json!({"tie": "Nope"}),
            json!({"tie": "Weld", "plane": "x"}),
            json!({"tie": "Weld", "flip": true}),
            json!({"tie": "Weld", "at": 100.0}),
            json!({"tie": "Weld", "body": "Left"}),
            json!({"tie": "Weld", "set": "all"}),
            json!({"tie": "Weld", "side": "negative"}),
            json!({"plane": "x", "at": 150.0, "side": "secondary"}),
        ] {
            assert!(s.execute("results.free_body", &bad).is_err(), "{bad}");
        }
    }
}
