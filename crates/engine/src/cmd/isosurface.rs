//! `results.isosurface`: the part of a solved step where a field is above or below a value, closed by the
//! surface at the value, with the surface's area and the part's volume ([`fieldcraft_render::section`]).

use std::sync::Arc;

use fieldcraft_render::Vec3;
use fieldcraft_render::section::{Level, level_caps, level_volume};
use serde_json::{Value, json};

use super::opt;
use super::path::current_result;
use super::results::{Want, contour, step_for, view_of};
use crate::requirement::Requirement;
use crate::results::{Field, Quantity, range, safety_factor_extrema, shown};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const ISOSURFACE: CommandSpec = CommandSpec {
    id: "results.isosurface",
    label: "Iso-surface",
    params: r#"{"step": "Load", "field": "von_mises", "value": 180, "keep": "above"} — shows only the part of the mesh where the contour's field is above (or, with `keep` "below", below) `value`, closed by the iso-surface at the value: where the stress passes an allowable, or how deep the heat has gone. `field` is any of results.contour's (left out: the one shown); `value` is in the field's display unit or carries its own, within the field's range (left out: the one shown, at first the middle of the range). Another field, or `show: false`, brings the whole part back; the frame or mode shown and a section (view.section) apply. Replies as results.contour does, with `isosurface`: the `value`, `keep`, the surface's `area` inside the solid elements, the `volume` kept and the `total_volume` of the elements shown (undeformed), and its `share`. The field is linear between the nodes. Shell faces are cut at the value too, and count in no volume. Fluid steps have results.slice instead"#,
    form: Some(super::forms::ISOSURFACE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Mesh("results.isosurface"))?;
    if opt::<bool>(p, "show")? == Some(false) {
        view_of(s, &step)?.level = None;
        return Ok(s.results_report());
    }
    let result = current_result(s, &step)?;
    if result.kind().is_flow() {
        return Err(EngineError::Params(format!(
            "step `{step}` is a fluid step: its field is shown on slices (results.slice), not as an iso-surface"
        )));
    }
    // Choosing the field hides an imported result: a refusal shows it again.
    let before = (s.results_view.clone(), s.external_view.clone());
    let reply = show(s, p, &step, &result);
    if reply.is_err() {
        (s.results_view, s.external_view) = before;
    }
    reply
}

/// `value` as the field stores it: a number in the input's display units, or text with a unit.
fn stored(s: &Session, field: Field, result: &StepResult, value: &Value) -> Result<f64> {
    let input = s.input_units();
    match field.quantity().filter(|_| !field.is_mode_shape(result)) {
        Some(q) if !value.is_number() => crate::units::read(value, q, input)
            .ok_or_else(|| EngineError::invalid("value", "must be a number"))?
            .map_err(|e| EngineError::invalid("value", e.to_string())),
        _ => value
            .as_f64()
            .filter(|v| v.is_finite())
            .map(|v| field.stored(result, v, input))
            .ok_or_else(|| EngineError::invalid("value", "must be a number")),
    }
}

fn show(s: &mut Session, p: &Value, step: &str, result: &Arc<StepResult>) -> Result<Value> {
    let above = match opt::<String>(p, "keep")?.as_deref() {
        None => None,
        Some("above") => Some(true),
        Some("below") => Some(false),
        Some(_) => return Err(EngineError::invalid("keep", "must be \"above\" or \"below\"")),
    };
    if let Some(field) = opt::<String>(p, "field")? {
        contour(s, &json!({"step": step, "field": field}))?;
    }
    let view = view_of(s, step)?.clone();
    let field = view.contour.ok_or_else(|| EngineError::invalid("field", "choose one: no contour is shown"))?;
    let values = s.field_values(result, field, view.pick())?;
    let nodes = result.nodes();
    let none = || EngineError::Params(format!("step `{step}` has no {} to cut at", field.label().to_lowercase()));
    // A factor is infinite where nothing is stressed: a value above the finite ones cuts there.
    let ((_, min), (_, max)) = safety_factor_extrema(nodes, &values).ok_or_else(none)?;
    let value = match p.get("value").filter(|v| !v.is_null()) {
        Some(v) => stored(s, field, result, v)?,
        None => match view.level.map(|l| l.value).filter(|v| (min..=max).contains(v)) {
            Some(shown) => shown,
            None => {
                let ((_, low), (_, high)) = range(nodes, &values).ok_or_else(none)?;
                0.5 * low + 0.5 * high
            }
        },
    };
    let units = s.units();
    let as_shown = |v: f64| field.shown(result, v, units);
    if !(min..=max).contains(&value) {
        return Err(EngineError::invalid("value", format!("must be between the field's {} and {}", as_shown(min), as_shown(max))));
    }
    let level = Level { value, above: above.or(view.level.map(|l| l.above)).unwrap_or(true) };

    view_of(s, step)?.level = Some(level);
    let part = part(s, result, field, &values, &level);
    let mut out = s.results_report();
    out["isosurface"] = part;
    Ok(out)
}

/// The iso-surface at `level` of `field`, whose nodal `values` are `result`'s, and the part it leaves, on the
/// undeformed mesh, in the display units.
fn part(s: &Session, result: &StepResult, field: Field, values: &[f64], level: &Level) -> Value {
    let (nodes, units) = (result.nodes(), s.units());
    let position = |l: u32| s.model.node(l).map(|n| Vec3::from(n.xyz));
    let at = |l: u32| nodes.binary_search(&l).ok().and_then(|i| values.get(i).copied()).unwrap_or(f64::NAN);
    let hidden = s.hidden_elements();
    let area: f64 =
        level_caps(&s.model, &position, &hidden, &at, level).iter().map(|c| c.positions()).map(|[a, b, c]| 0.5 * (b - a).cross(c - a).len()).sum();
    let (volume, total) = level_volume(&s.model, &position, &hidden, &at, level);
    json!({
        "value": field.shown(result, level.value, units),
        "unit": field.unit(result, units),
        "keep": if level.above { "above" } else { "below" },
        "area": shown(Quantity::Area, area, units),
        "volume": shown(Quantity::Volume, volume, units),
        "total_volume": shown(Quantity::Volume, total, units),
        "share": if total > 0.0 { json!(volume / total) } else { Value::Null },
    })
}

impl Session {
    /// What `results.isosurface` replies of the iso-surface shown, at the frame or mode shown; `None` when
    /// none is shown, or its field is not while the result is stale.
    pub fn isosurface(&self) -> Option<Value> {
        let view = self.results_view.as_ref()?;
        let (level, field) = (view.level?, view.contour?);
        let (result, current) = self.latest_result(&view.step)?;
        // The plot withholds such a field too.
        if field.needs_current_solve() && !current {
            return None;
        }
        let values = self.field_values(result, field, view.pick()).ok()?;
        Some(part(self, result, field, &values, &level))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::view::Palette;

    /// A block 20 × 30 × 120 mm, 20 °C at its lower end and 30 °C at its upper one: linear between.
    fn conducting() -> Session {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa", "temperature": "°C"}},
            {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[20,0,0],[20,30,0],[0,30,0],[0,0,120],[20,0,120],[20,30,120],[0,30,120]], "divisions": [2,2,12], "faces": {"1": "cold", "2": "hot"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "cold", "geometry": [{"body": "Bar", "face": "cold"}]}},
            {"command": "model.set.create", "params": {"name": "hot", "geometry": [{"body": "Bar", "face": "hot"}]}},
            {"command": "model.material.create", "params": {"name": "M", "thermal": {"conductivity": "15 W/(m*K)"}}},
            {"command": "model.section.create", "params": {"name": "Bar", "set": "all", "material": "M", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Cold", "type": "temperature", "target": {"set": "cold"}, "value": "20 °C"}},
            {"command": "model.boundary_condition.create", "params": {"name": "Hot", "type": "temperature", "target": {"set": "hot"}, "value": "30 °C"}},
            {"command": "model.step.create", "params": {"name": "Conduction", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Cold", "Hot"]}},
            {"command": "solve.heat", "params": {"step": "Conduction"}}
        ]))
        .unwrap();
        s
    }

    fn number(r: &Value, key: &str) -> f64 {
        r["isosurface"][key].as_f64().unwrap_or(f64::NAN)
    }

    /// 27.4 °C lies 88.8 mm up the bar: a surface of its cross-section, with 0.26 of its volume above.
    /// The drawing keeps that part, and all of it again without the surface.
    #[test]
    fn an_isotherm_cuts_a_bar_at_its_height() {
        let mut s = conducting();
        s.results_view = None;
        assert_eq!(Field::form_unit(&s, Some("Conduction"), None).map(|f| f.0), Some(Quantity::Temperature), "a step not shown yet");
        let journal = s.journal.len();
        let top = |s: &Session| {
            let (scene, ..) = crate::view::scene(s, &Palette::LIGHT);
            scene.tris.iter().flat_map(|t| t.p).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.z), b.max(p.z)))
        };
        let whole = top(&s);
        let r = s.execute("results.isosurface", &json!({"field": "temperature", "value": 27.4})).unwrap();
        assert_eq!(s.journal.len(), journal, "a view, not an edit");
        assert!((number(&r, "area") - 600.0).abs() < 1e-5 && (number(&r, "volume") - 18_720.0).abs() < 1e-3, "{r}");
        assert!((number(&r, "total_volume") - 72_000.0).abs() < 1e-3 && (number(&r, "share") - 0.26).abs() < 1e-8, "{r}");
        assert_eq!((r["isosurface"]["unit"].as_str(), r["isosurface"]["keep"].as_str()), (Some("°C"), Some("above")));
        assert!((r["view"]["level"]["value"].as_f64().unwrap() - 27.4).abs() < 1e-9, "{r}");
        let (low, high) = top(&s);
        assert!((low - 0.0888).abs() < 1e-8 && high == whole.1, "{low} to {high}");

        assert_eq!(Field::form_unit(&s, None, None), Some((Quantity::Temperature, "°C".into())), "what the form's value is of");

        // The value stays, the other side; then a value with its unit.
        let r = s.execute("results.isosurface", &json!({"keep": "below"})).unwrap();
        assert!((number(&r, "share") - 0.74).abs() < 1e-8 && (number(&r, "value") - 27.4).abs() < 1e-9, "{r}");
        let (low, high) = top(&s);
        assert!(low == whole.0 && (high - 0.0888).abs() < 1e-8, "{low} to {high}");
        let r = s.execute("results.isosurface", &json!({"value": "295.75 K"})).unwrap();
        assert!((number(&r, "value") - 22.6).abs() < 1e-9 && (number(&r, "share") - 0.26).abs() < 1e-8, "{r}");

        let r = s.execute("results.isosurface", &json!({"show": false})).unwrap();
        assert!(r["isosurface"].is_null() && r["view"]["level"].is_null(), "{r}");
        assert_eq!(top(&s), whole);
    }

    /// A rod held at one end moves the most at the other: half of it is above the middle.
    #[test]
    fn a_line_element_is_cut_too() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "rod2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "rod", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "held", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "end", "nodes": [2]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "rod", "set": "rod", "material": "Steel", "kind": {"type": "rod", "area": 1}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Held", "type": "displacement", "target": {"set": "held"}, "values": [0, 0, 0, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "Guide", "type": "displacement", "target": {"set": "end"}, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "Pull", "type": "force", "target": {"set": "end"}, "vector": [10, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Held", "Guide"], "loads": ["Pull"]}},
            {"command": "solve.static", "params": {"step": "Load"}},
            {"command": "results.deformed", "params": {"step": "Load", "show": false}},
            {"command": "results.contour", "params": {"step": "Load", "field": "displacement"}}
        ]))
        .unwrap();
        let end = s.model.node(2).unwrap().xyz[0];
        let from = |s: &Session| {
            let (scene, ..) = crate::view::scene(s, &Palette::LIGHT);
            let along = |l: &&fieldcraft_render::SceneLine| l.width == crate::view::LINE_ELEMENT_WIDTH && l.b.x == end;
            scene.lines.iter().find(along).map(|l| l.a.x / end)
        };
        assert_eq!(from(&s), Some(0.0));
        s.execute("results.isosurface", &json!({"step": "Load"})).unwrap();
        assert!((from(&s).unwrap() - 0.5).abs() < 1e-9, "{:?}", from(&s));
    }

    /// Two bars, one of them without a load: its factor of safety is infinite, and a value above every finite
    /// factor keeps that bar alone.
    #[test]
    fn an_infinite_factor_is_within_the_range() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (body, x) in [("Loaded", 0), ("Idle", 100)] {
            let corners = json!([[x, 0, 0], [x + 10, 0, 0], [x + 10, 10, 0], [x, 10, 0], [x, 0, 40], [x + 10, 0, 40], [x + 10, 10, 40], [x, 10, 40]]);
            let block = json!({"body": body, "kind": "hex8", "corners": corners, "divisions": [1,1,4], "faces": {"1": "foot", "2": "head"}});
            s.execute("mesh.block", &block).unwrap();
        }
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Loaded"}, {"body": "Idle"}]}},
            {"command": "model.set.create", "params": {"name": "feet", "geometry": [{"body": "Loaded", "face": "foot"}, {"body": "Idle", "face": "foot"}]}},
            {"command": "model.set.create", "params": {"name": "head", "geometry": [{"body": "Loaded", "face": "head"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 240}},
            {"command": "model.section.create", "params": {"name": "all", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Feet", "type": "fixed", "target": {"set": "feet"}}},
            {"command": "model.load.create", "params": {"name": "Pull", "type": "force", "target": {"set": "head"}, "vector": [0, 0, 1000]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Feet"], "loads": ["Pull"]}},
            {"command": "solve.static", "params": {"step": "Load"}}
        ]))
        .unwrap();
        // The middle is of the finite factors.
        let r = s.execute("results.isosurface", &json!({"field": "safety_factor"})).unwrap();
        assert!(number(&r, "value").is_finite(), "{r}");
        let result = s.latest_result("Load").unwrap().0.clone();
        let pick = s.results_view.as_ref().unwrap().pick();
        let values = s.field_values(&result, Field::SafetyFactor, pick).unwrap();
        assert!(values.contains(&f64::INFINITY));
        let ((_, least), (_, most)) = range(result.nodes(), &values).unwrap();
        let r = s.execute("results.isosurface", &json!({"value": 2.0 * most})).unwrap();
        assert!((number(&r, "share") - 0.5).abs() < 1e-12, "{r}");
        let (scene, ..) = crate::view::scene(&s, &Palette::LIGHT);
        assert!(!scene.tris.is_empty() && scene.tris.iter().flat_map(|t| t.p).all(|p| p.x > 0.05), "the idle bar alone");
        assert!(s.execute("results.isosurface", &json!({"value": 0.5 * least})).is_err());
        assert_eq!(s.isosurface().unwrap()["share"], r["isosurface"]["share"], "what the panel reads");
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 200})).unwrap();
        assert!(s.isosurface().is_none(), "the factor is withheld until the step is solved again");
    }

    /// Left out, the value is the middle of the field's range; another field forgets it.
    #[test]
    fn the_value_starts_in_the_middle_and_goes_with_its_field() {
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        let r = s.execute("results.isosurface", &json!({"field": "displacement"})).unwrap();
        let share = number(&r, "share");
        assert!(share > 0.0 && share < 0.5, "less than half of a cantilever moves more than half as far as its tip: {r}");
        s.execute("results.contour", &json!({"field": "displacement", "bands": 6})).unwrap();
        assert!(s.results_view.as_ref().is_some_and(|v| v.level.is_some()), "the bands keep it");
        s.execute("results.contour", &json!({"field": "von_mises"})).unwrap();
        assert!(s.results_view.as_ref().is_some_and(|v| v.level.is_none()));
    }

    /// A refusal leaves the display as it was.
    #[test]
    fn hostile_params_are_refused() {
        let mut s = conducting();
        s.execute("results.isosurface", &json!({"field": "temperature", "value": 25})).unwrap();
        s.set_external_results(crate::external_view::tests::fixture()).unwrap();
        let before = (s.results_view.clone(), s.external_view.clone());
        assert!(before.1.as_ref().is_some_and(|v| v.show), "an imported result on show stays there");
        for p in [
            json!({"value": 31}),
            json!({"value": -400}),
            json!({"value": "25 N"}),
            json!({"value": "hot"}),
            json!({"value": [25]}),
            json!({"value": 25, "keep": "beside"}),
            json!({"value": 25, "field": "nope"}),
            json!({"value": 25, "field": "von_mises"}),
            json!({"value": 25, "field": "none"}),
            json!({"value": 25, "step": "Nope"}),
        ] {
            let e = s.execute("results.isosurface", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
            assert!((&s.results_view, &s.external_view) == (&before.0, &before.1), "{p}");
        }
    }
}
