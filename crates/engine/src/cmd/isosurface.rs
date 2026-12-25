//! `results.isosurface`: the part of a solved step where a field is above or below a value, closed by the
//! surface at the value, with the surface's area and the part's volume ([`fieldcraft_render::section`]).

use fieldcraft_render::Vec3;
use fieldcraft_render::section::{Level, level_caps, level_volume};
use serde_json::{Value, json};

use super::opt;
use super::path::current_result;
use super::results::{Want, contour, step_for, view_of};
use crate::requirement::Requirement;
use crate::results::{Field, Quantity, field_values, range, shown};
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
    let before = s.results_view.clone();
    let reply = show(s, p, &step, &result);
    if reply.is_err() {
        s.results_view = before;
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

fn show(s: &mut Session, p: &Value, step: &str, result: &StepResult) -> Result<Value> {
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
    let values = field_values(&s.model, result, field, view.pick())?;
    let nodes = result.nodes();
    let ((_, min), (_, max)) =
        range(nodes, &values).ok_or_else(|| EngineError::Params(format!("step `{step}` has no {} to cut at", field.label().to_lowercase())))?;
    let value = match p.get("value").filter(|v| !v.is_null()) {
        Some(v) => stored(s, field, result, v)?,
        None => view.level.map(|l| l.value).filter(|v| (min..=max).contains(v)).unwrap_or(0.5 * min + 0.5 * max),
    };
    let units = s.units();
    let as_shown = |v: f64| field.shown(result, v, units);
    if !(min..=max).contains(&value) {
        return Err(EngineError::invalid("value", format!("must be between the field's {} and {}", as_shown(min), as_shown(max))));
    }
    let level = Level { value, above: above.or(view.level.map(|l| l.above)).unwrap_or(true) };

    // On the undeformed mesh.
    let position = |l: u32| s.model.node(l).map(|n| Vec3::from(n.xyz));
    let at = |l: u32| nodes.binary_search(&l).ok().and_then(|i| values.get(i).copied()).unwrap_or(f64::NAN);
    let hidden = s.hidden_elements();
    let area: f64 =
        level_caps(&s.model, &position, &hidden, &at, &level).iter().map(|c| c.positions()).map(|[a, b, c]| 0.5 * (b - a).cross(c - a).len()).sum();
    let (volume, total) = level_volume(&s.model, &position, &hidden, &at, &level);
    let part = json!({
        "value": as_shown(value),
        "unit": field.unit(result, units),
        "keep": if level.above { "above" } else { "below" },
        "area": shown(Quantity::Area, area, units),
        "volume": shown(Quantity::Volume, volume, units),
        "total_volume": shown(Quantity::Volume, total, units),
        "share": if total > 0.0 { json!(volume / total) } else { Value::Null },
    });
    view_of(s, step)?.level = Some(level);
    let mut out = s.results_report();
    out["isosurface"] = part;
    Ok(out)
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
        let before = s.results_view.clone();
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
            assert_eq!(s.results_view, before, "{p}");
        }
    }
}
