//! Evaluate the undeformed throat rectangles with the solid path index. Each interpolation
//! uses the containing element's extrapolated tensor, preserving jumps between elements.
//! See [`fieldcraft_fem::weld_group`] for the section theory and stress conventions.

use fieldcraft_fem::weld_group::{Allowables, DEFAULT_POINTS_ALONG, DEFAULT_POINTS_THROAT, Group, Segment};
use fieldcraft_model::units::Quantity;
use serde_json::Value;

use super::path::{current_result, path_index};
use super::results::{Want, step_for};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::results::{Kind, shown_all};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const WELD_GROUP: CommandSpec = CommandSpec {
    id: "results.weld.group",
    label: "Weld Group",
    params: r#"{"step": "Load", "segments": [{"name": "Base", "root_start": [0,0,0], "root_end": [10,0,0], "throat_end": [0,1,0]}], "plane_normal"?: [0,0,1], "points_along": 11, "points_throat": 7, "allowable_shear"?: stress, "allowable_equivalent"?: stress, "allowable_normal"?: stress} — Assess 1 to 32 named straight welds in linear static solid results. Enter undeformed coordinates in display units. Each root direction crossed with the perpendicular from root_start towards throat_end sets the positive traction normal. The absolute cosine must be at most 0.001. Roots must share a plane within 0.001 of their span. Its normal defaults to the oriented root plane normal or the first throat normal for collinear roots. The u axis follows the first root and v completes the right-handed frame. Odd Simpson grids (3–201 along, 3–101 across) must lie inside solved solids. All stations on each segment's grid share a budget of 2,000,000 visits to the element index. The sampler stops with an error if a large mesh or dense grid exceeds this limit. Returns line-throat area, centroid and second moments, integrated forces and centroidal moments, signed mean tractions and FE peaks, plus elastic direct, torsional and bending stresses along each root and at the worst endpoint. Positive allowables give utilisation and safety factor (null at zero demand) at the FE peaks. The largest FE utilisation governs. The shear limit also checks the elastic estimate. When elastic_bending_defined is false, the estimate omits unsupported bending and the command skips the elastic_shear allowable check. No code strengths are assumed."#,
    form: Some(super::forms::WELD_GROUP),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run,
};

// Preserve sampler errors while mapping FEM failures to parameters only for this command.
struct AssessError(EngineError);

impl From<fieldcraft_fem::Error> for AssessError {
    fn from(error: fieldcraft_fem::Error) -> Self {
        Self(EngineError::Params(error.to_string()))
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::LinearStaticMesh(WELD_GROUP.id))?;
    let result = current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::invalid("step", "select a linear static result"));
    };
    if s.model.sections().values().any(|section| section.kind.extent().is_some()) {
        return Err(EngineError::invalid("step", "weld groups require 3D solids, not 2D or axisymmetric elements"));
    }
    if r.elements.is_empty() || !r.elements.is_sorted_by_key(|e| e.label) {
        return Err(EngineError::invalid("step", "missing or unordered element stresses, solve the step again with stress output"));
    }

    if let Some(problem) = crate::schema::problems(super::forms::WELD_GROUP, p).into_iter().next() {
        return Err(EngineError::Param(problem));
    }
    let segments: Vec<Segment> = req(p, "segments")?;
    let group = Group::new(
        &segments,
        opt(p, "plane_normal")?,
        opt(p, "points_along")?.unwrap_or(DEFAULT_POINTS_ALONG),
        opt(p, "points_throat")?.unwrap_or(DEFAULT_POINTS_THROAT),
        Allowables { shear: opt(p, "allowable_shear")?, equivalent: opt(p, "allowable_equivalent")?, normal: opt(p, "allowable_normal")? },
    )
    .map_err(|e| EngineError::Params(e.to_string()))?;
    let index = path_index(s, &step, &result)?;
    let sample = |name: &str, points: &[[f64; 3]]| -> Result<_> {
        let samples = index.tensors(&s.model, points, |label| {
            r.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|k| r.elements.get(k)).map(|e| e.nodal.as_slice())
        })?;
        points
            .iter()
            .zip(samples)
            .enumerate()
            .map(|(i, (&point, sample))| {
                sample.map(|(_, stress)| stress).ok_or_else(|| {
                    let [x, y, z] = shown_all(Quantity::Length, point, s.units());
                    let unit = s.units().symbol(Quantity::Length);
                    EngineError::invalid(
                        "segments",
                        format!("weld `{name}` station {} at [{x}, {y}, {z}] {unit} is outside the solid elements or lacks stresses", i + 1),
                    )
                })
            })
            .collect()
    };
    let assessment = group.assess(|name, points| sample(name, points).map_err(AssessError)).map_err(|e| e.0)?;
    let mut reply = serde_json::to_value(assessment).map_err(|e| EngineError::Params(e.to_string()))?;
    reply["step"] = Value::String(step);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::units::{DisplaySystem, Preset};
    use serde_json::json;

    // The throats cover the entire midsections of two independent bars. In bending,
    // Wilson's internal 1 − ζ² mode removes the parasitic shear linear in z from a
    // single brick. At ν = 0 the axial stress is constant in z and linear in y.
    fn pair(torsion: bool) -> (Session, Value) {
        let mut s = Session::default();
        s.limits.threads = 1;
        s.limits.max_hex_elements = 2;
        let mut segments = vec![];
        for (name, offset) in [("First", -4), ("Second", 4)] {
            let (x, y, w, h, load) = if torsion { (offset - 2, -6, 2, 12, if offset < 0 { -12 } else { 60 }) } else { (-6, offset, 12, 2, -24) };
            s.execute(
                "mesh.block",
                &json!({"body":name,"kind":"hex8","corners":[
                [x,y,-10],[x+w,y,-10],[x+w,y+h,-10],[x,y+h,-10],
                [x,y,10],[x+w,y,10],[x+w,y+h,10],[x,y+h,10]
            ],"divisions":[1,1,1],"faces":{"1":"clamp","2":"tip"}}),
            )
            .unwrap();
            s.execute("model.set.create", &json!({"name":name,"geometry":[{"body":name,"face":"tip"}]})).unwrap();
            s.execute("model.load.create", &json!({"name":name,"type":"force","target":{"set":name},"vector":[0,load,0]})).unwrap();
            let (start, end, throat) =
                if torsion { ([offset, -6, 0], [offset, 6, 0], [offset - 2, -6, 0]) } else { ([-6, offset, 0], [6, offset, 0], [-6, offset + 2, 0]) };
            segments.push(json!({"name":name,"root_start":start,"root_end":end,"throat_end":throat}));
        }
        let bcs = if torsion { json!(["Fix", "Guide"]) } else { json!(["Fix"]) };
        s.run_script(&json!([
            {"command":"model.set.create","params":{"name":"Bars","geometry":[{"body":"First"},{"body":"Second"}]}},
            {"command":"model.set.create","params":{"name":"Ends","geometry":[{"body":"First","face":"clamp"},{"body":"Second","face":"clamp"}]}},
            {"command":"model.set.create","params":{"name":"Tips","geometry":[{"body":"First","face":"tip"},{"body":"Second","face":"tip"}]}},
            {"command":"model.material.create","params":{"name":"Test","elastic":{"type":"isotropic","young":200000,"poisson":0.0}}},
            {"command":"model.section.create","params":{"name":"Solid","set":"Bars","material":"Test","kind":{"type":"solid"},"formulation":{"incompatible_modes": !torsion}}},
            {"command":"model.boundary_condition.create","params":{"name":"Fix","type":"fixed","target":{"set":"Ends"}}},
            {"command":"model.boundary_condition.create","params":{"name":"Guide","type":"symmetry","target":{"set":"Tips"},"plane":"z"}},
            {"command":"model.step.create","params":{"name":"Load","procedure":{"type":"static"},"boundary_conditions":bcs,"loads":["First","Second"]}},
            {"command":"solve.static","params":{"step":"Load"}}
        ])).unwrap();
        (s, json!({"step":"Load","segments":segments,"allowable_shear":2,"allowable_normal":5,"allowable_equivalent":4}))
    }

    fn close(v: &Value, path: &str, expected: f64) {
        let x = v.pointer(path).and_then(Value::as_f64).unwrap_or_else(|| panic!("missing {path}"));
        assert!((x - expected).abs() <= 1e-10 * expected.abs().max(1e-12), "{path}: {x} vs {expected}");
    }

    #[test]
    fn eccentric_vertical_pair_recovers_torque_and_critical_corner() {
        let (mut s, p) = pair(true);
        let n = s.journal.len();
        let v = s.execute(WELD_GROUP.id, &p).unwrap();
        assert_eq!(s.journal.len(), n);
        let (a, b, d, load, e) = (2.0, 8.0, 12.0, 48.0, 5.0);
        let area = 2.0 * a * d;
        let j = a * d * (3.0 * b * b + d * d) / 6.0;
        let twist = load * e / j;
        let peak = libm::hypot(load / area + twist * b / 2.0, twist * d / 2.0);
        close(&v, "/total_area", area);
        close(&v, "/j_polar", j);
        close(&v, "/direct_shear_u", load);
        close(&v, "/torque", load * e);
        close(&v, "/elastic_peak/resultant_shear", peak);
        close(&v, "/checks/elastic_shear/utilisation", peak / 2.0);
        close(&v, "/checks/shear/utilisation", 1.25);
        assert_eq!(v["governing"], "shear");
        assert_eq!(v["elastic_peak"]["segment"], "Second");
    }

    #[test]
    fn horizontal_pair_recovers_tip_bending_and_direct_shear() {
        let (mut s, p) = pair(false);
        let v = s.execute(WELD_GROUP.id, &p).unwrap();
        let (a, b, d, load, arm) = (2.0, 12.0, 8.0, 48.0, 10.0);
        let area = 2.0 * a * b;
        let i = a * b * d * d / 2.0;
        close(&v, "/total_area", area);
        close(&v, "/i_uu", i);
        close(&v, "/direct_shear_v", -load);
        close(&v, "/bending_moment_u", load * arm);
        close(&v, "/elastic_peak/resultant_shear", libm::hypot(load / area, load * arm * d / (2.0 * i)));
        assert_eq!(v["elastic_bending_defined"], true);
    }

    #[test]
    fn projected_throat_and_nested_results_follow_display_units() {
        let (mut s, mut p) = pair(true);
        p["segments"][0]["throat_end"][1] = json!(-5.999);
        p["plane_normal"] = json!([0, 0, 2]);
        let mm = s.execute(WELD_GROUP.id, &p).unwrap();
        close(&mm, "/segments/0/throat", 2.0);
        close(&mm, "/segments/0/throat_end/1", -6.0);
        close(&mm, "/total_area", 48.0);
        assert_eq!(mm["units"]["second_moment_of_area"], "mm⁴");
        let typed = s.params_with_units(WELD_GROUP.id, &p);
        let display = s.units().clone();
        s.default_units = DisplaySystem::new(Preset::MKgS);
        let si = s.execute(WELD_GROUP.id, &typed).unwrap();
        assert_eq!(si["units"]["second_moment_of_area"], "m⁴");
        use Quantity::*;
        for (path, q) in [
            ("/total_area", Area),
            ("/i_uu", SecondMomentOfArea),
            ("/i_vv", SecondMomentOfArea),
            ("/j_polar", SecondMomentOfArea),
            ("/i_max", SecondMomentOfArea),
            ("/i_min", SecondMomentOfArea),
            ("/torque", Moment),
            ("/span", Length),
            ("/segments/0/root_start/0", Length),
            ("/segments/0/throat", Length),
            ("/segments/1/area", Area),
            ("/segments/1/local_force/2", Force),
            ("/segments/1/moment_centroid_global/2", Moment),
            ("/segments/1/mean/tau_parallel", Pressure),
            ("/segments/1/peak/resultant_shear/value", Pressure),
            ("/segments/1/elastic/0/torsional_shear/0", Pressure),
            ("/peak/resultant_shear/position/0", Length),
            ("/elastic_peak/primary_shear/0", Pressure),
            ("/elastic_peak/resultant_shear", Pressure),
            ("/checks/shear/allowable", Pressure),
        ] {
            let x = mm.pointer(path).unwrap().as_f64().unwrap();
            close(&si, path, display.to_si(q, x).unwrap());
        }
        close(&si, "/checks/shear/utilisation", 1.25);
    }

    #[test]
    fn an_implicit_step_skips_modes_and_a_stale_solution_is_refused() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        s.execute("solve.frequency", &json!({"step":"Modes"})).unwrap();
        s.execute("results.modes", &json!({"step":"Modes","mode":1})).unwrap();
        let mut group = json!({"segments":[{"name":"Root","root_start":[1,0.5,0.5],"root_end":[2,0.5,0.5],"throat_end":[1,0.75,0.5]}]});
        let result = s.execute(WELD_GROUP.id, &group).unwrap();
        assert_eq!(result["step"], "Bend");
        assert_eq!(result["governing"], Value::Null);
        group["step"] = json!("Modes");
        let err = s.execute(WELD_GROUP.id, &group).unwrap_err().to_string();
        assert!(err.contains("linear static"), "{err}");
        group["step"] = json!("Bend");
        s.execute("model.material.edit", &json!({"name":"Mat","elastic":{"type":"isotropic","young":1200,"poisson":0.25},"density":1})).unwrap();
        let err = s.execute(WELD_GROUP.id, &group).unwrap_err().to_string();
        assert!(err.contains("stale"), "{err}");
    }

    #[test]
    fn invalid_inputs_are_refused_before_sampling_and_gaps_identify_the_weld() {
        let (mut s, p) = pair(true);
        let before = s.model.clone();
        for (path, bad) in [
            ("/segments", json!([])),
            ("/segments", json!(vec![p["segments"][0].clone(); 33])),
            ("/segments/1/name", json!("FIRST")),
            ("/segments/0/name", json!(" ")),
            ("/segments/1/root_end/2", json!(2)),
            ("/segments/1/throat_end/1", json!(-5)),
            ("/segments/0/root_end", p["segments"][0]["root_start"].clone()),
            ("/allowable_shear", json!(0)),
            ("/allowable_normal", json!(-1)),
            ("/allowable_equivalent", json!("NaN")),
        ] {
            let mut input = p.clone();
            *input.pointer_mut(path).unwrap() = bad;
            let err = s.execute(WELD_GROUP.id, &input).unwrap_err();
            assert!(!matches!(err, EngineError::Internal { .. }), "{path}: {err}");
        }
        for (key, bad) in
            [("points_along", json!(2)), ("points_throat", json!(4)), ("points_along", json!(u64::MAX)), ("plane_normal", json!([0, 0, 0]))]
        {
            let mut input = p.clone();
            input[key] = bad;
            assert!(matches!(s.execute(WELD_GROUP.id, &input), Err(EngineError::Param(_) | EngineError::Params(_))));
        }
        let mut outside = p;
        outside["segments"][0]["root_end"][1] = json!(12);
        let error = s.execute(WELD_GROUP.id, &outside).unwrap_err().to_string();
        assert!(error.contains("First") && error.contains("outside") && error.contains("mm"), "{error}");
        assert_eq!(s.model, before);
    }
}
