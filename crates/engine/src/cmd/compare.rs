//! `results.compare`: the main outcomes of two solved steps side by side, with the change from the
//! first to the second. The outcomes are the numbers a solve replies (the largest displacement, the
//! reaction, the natural frequencies, …), read from the stored results, so the two may be of different
//! meshes and either may be stale: that is how a design is compared with the one before it.

use std::collections::BTreeMap;

use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::results::{Cell, Table, Want, step_for};
use super::solve::{harmonic_peak, settled};
use crate::requirement::Requirement;
use crate::results::{Kind, magnitude, range, shown, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const COMPARE: CommandSpec = CommandSpec {
    id: "results.compare",
    label: "Compare Runs",
    params: r#"{"step": "Load", "with": "Load 2", "path"?: "compare.csv"} — the main outcomes of two solved steps side by side, `step` the one compared against. Each of `rows` has its `quantity` (with its `mode`, from 1, for modes), `unit`, the `value` in `step` and in `with` (with the `node`, or for the plastic strain the `element`, it is at; labels are each mesh's own), their `difference` (with less step, in `difference_unit`) and `relative_change` (the difference over the size of `step`'s value; null where that is 0, and for temperatures). A quantity only one of them has is listed with null for the other; `shared` counts those both have. Static steps, in their final state: max_displacement, max_von_mises (at the nodes, as the solve replies it), reaction (its magnitude) and reaction_x/y/z, and where they have them load_factor, max_plastic_strain, max_temperature and min_temperature; frequency: total_mass and frequency per mode; buckling: buckling_factor per mode; heat: max_temperature, min_temperature and max_heat_flux at the end; harmonic: peak_amplitude and peak_frequency; explicit and implicit dynamics, at the end: time, total_mass, max_displacement and the kinetic, internal, external and plastic energies; cavity: resonance and quality per mode; magnetostatic: max_flux_density. Modes are paired by their number, not by their shape. Fluid and driven electromagnetic steps are refused. The meshes may differ, and a result may be stale (`stale`, `with_stale`), so a step solved before a change of the model can be compared with another solved after it. With `path` the rows are written as CSV too. A query: not journalled"#,
    form: Some(super::forms::RESULTS_COMPARE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: compare,
};

/// One number of a result, in SI.
#[derive(Debug, Clone, PartialEq)]
struct Outcome {
    id: &'static str,
    /// The mode it is of, from 1.
    mode: Option<usize>,
    quantity: Quantity,
    value: f64,
    /// Where it is: `node` or `element`, and the label.
    at: Option<(&'static str, u32)>,
}

impl Outcome {
    fn new(id: &'static str, quantity: Quantity, value: f64) -> Outcome {
        Outcome { id, mode: None, quantity, value, at: None }
    }

    fn at_node(id: &'static str, quantity: Quantity, (node, value): (u32, f64)) -> Outcome {
        Outcome { at: Some(("node", node)), ..Outcome::new(id, quantity, value) }
    }

    fn of_mode(id: &'static str, index: usize, quantity: Quantity, value: f64) -> Outcome {
        Outcome { mode: Some(index + 1), ..Outcome::new(id, quantity, value) }
    }

    /// What pairs it with the other result's.
    fn key(&self) -> (&'static str, Option<usize>) {
        (self.id, self.mode)
    }
}

/// The smallest and largest finite value, with their labels.
fn ends(values: impl Iterator<Item = (u32, f64)>) -> Option<((u32, f64), (u32, f64))> {
    let (labels, values): (Vec<u32>, Vec<f64>) = values.unzip();
    range(&labels, &values)
}

/// The largest magnitude of a nodal vector.
fn longest(id: &'static str, quantity: Quantity, nodes: &[u32], vectors: &[[f64; 3]]) -> Option<Outcome> {
    ends(nodes.iter().copied().zip(vectors.iter().map(|v| magnitude(*v)))).map(|(_, most)| Outcome::at_node(id, quantity, most))
}

/// The largest and smallest nodal temperature.
fn temperatures(nodes: &[u32], values: &[f64]) -> Vec<Outcome> {
    range(nodes, values).map_or_else(Vec::new, |(least, most)| {
        vec![Outcome::at_node("max_temperature", Quantity::Temperature, most), Outcome::at_node("min_temperature", Quantity::Temperature, least)]
    })
}

/// The outcomes of a result, in the order they are listed.
fn outcomes(result: &StepResult) -> Result<Vec<Outcome>> {
    let mut out = Vec::new();
    match result.kind() {
        Kind::Static(r) => {
            if let Some(last) = r.nonlinear.as_ref().and_then(|h| h.frames.last()) {
                out.push(Outcome::new("load_factor", Quantity::Dimensionless, last.load_factor));
            }
            out.extend(longest("max_displacement", Quantity::Length, &r.nodes, &r.displacement));
            out.extend(range(&r.nodes, &r.von_mises).map(|(_, most)| Outcome::at_node("max_von_mises", Quantity::Pressure, most)));
            let strains = r.elements.iter().flat_map(|e| e.plastic_strain.iter().map(|v| (e.label, *v)));
            if let Some((_, (element, value))) = ends(strains) {
                out.push(Outcome { at: Some(("element", element)), ..Outcome::new("max_plastic_strain", Quantity::Dimensionless, value) });
            }
            // As the solve's own reply gives it: a grid solve's reactions are settled by all its forces.
            let reaction = match result.grid() {
                Some(g) => super::solve::without_round_off(r.reaction_total, g.forces),
                None => settled(r.reaction_total, &r.reaction),
            };
            out.push(Outcome::new("reaction", Quantity::Force, magnitude(reaction)));
            for (id, value) in ["reaction_x", "reaction_y", "reaction_z"].into_iter().zip(reaction) {
                out.push(Outcome::new(id, Quantity::Force, value));
            }
            if let Some(t) = &r.temperature {
                out.extend(temperatures(&r.nodes, t));
            }
        }
        Kind::Frequency(r) => {
            out.push(Outcome::new("total_mass", Quantity::Mass, r.total_mass));
            out.extend(r.modes.iter().enumerate().map(|(i, m)| Outcome::of_mode("frequency", i, Quantity::Frequency, m.frequency)));
        }
        Kind::Buckling(r) => {
            out.extend(r.modes.iter().enumerate().map(|(i, m)| Outcome::of_mode("buckling_factor", i, Quantity::Dimensionless, m.eigenvalue)));
        }
        Kind::Heat(r) => {
            out.extend(temperatures(&r.nodes, r.temperature()));
            out.extend(longest("max_heat_flux", Quantity::HeatFlux, &r.nodes, &r.flux));
        }
        Kind::Harmonic(r) => {
            if let Some((node, frequency, amplitude)) = harmonic_peak(r) {
                out.push(Outcome::at_node("peak_amplitude", Quantity::Length, (node, amplitude)));
                out.push(Outcome::new("peak_frequency", Quantity::Frequency, frequency));
            }
        }
        Kind::Explicit(r) => {
            out.push(Outcome::new("time", Quantity::Time, r.time));
            out.push(Outcome::new("total_mass", Quantity::Mass, r.total_mass));
            out.extend(r.frames.last().and_then(|f| longest("max_displacement", Quantity::Length, &r.nodes, &f.displacement)));
            for (id, value) in [
                ("kinetic_energy", r.energy.kinetic),
                ("internal_energy", r.energy.internal),
                ("external_work", r.energy.external),
                ("plastic_work", r.energy.plastic),
            ] {
                out.push(Outcome::new(id, Quantity::Energy, value));
            }
        }
        Kind::Cavity(r) => {
            for (i, m) in r.modes.iter().enumerate() {
                out.push(Outcome::of_mode("resonance", i, Quantity::Frequency, m.frequency));
                out.extend(m.quality.map(|q| Outcome::of_mode("quality", i, Quantity::Dimensionless, q)));
            }
        }
        Kind::Magnetostatic(r) => out.extend(longest("max_flux_density", Quantity::MagneticFluxDensity, &r.nodes, &r.b)),
        Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => {
            return Err(EngineError::Params(format!(
                "step `{}` is a fluid or driven electromagnetic step, whose outcomes results.compare does not read yet",
                result.step()
            )));
        }
    }
    Ok(out)
}

/// The change from `a` to `b` over the size of `a`. A temperature has none: its zero is a matter of
/// the scale.
fn relative_change(quantity: Quantity, a: f64, b: f64) -> Option<f64> {
    if quantity == Quantity::Temperature || a == 0.0 {
        return None;
    }
    Some((b - a) / a.abs()).filter(|r| r.is_finite())
}

/// An outcome in one result, in the display system; null when it has none.
fn side(o: Option<&Outcome>, display: &DisplaySystem) -> Value {
    let Some(o) = o else { return Value::Null };
    let mut out = json!({"value": shown(o.quantity, o.value, display)});
    if let Some((what, label)) = o.at {
        out[what] = json!(label);
    }
    out
}

/// The row of an outcome that at least one result has.
fn row(a: Option<&Outcome>, b: Option<&Outcome>, display: &DisplaySystem) -> Option<Value> {
    let one = a.or(b)?;
    let change = match one.quantity {
        Quantity::Temperature => Quantity::TemperatureDifference,
        q => q,
    };
    let both = a.zip(b);
    let mut out = json!({
        "quantity": one.id,
        "unit": unit_of(one.quantity, display),
        "step": side(a, display),
        "with": side(b, display),
        "difference": both.map(|(a, b)| shown(change, b.value - a.value, display)),
        "difference_unit": unit_of(change, display),
        "relative_change": both.and_then(|(a, b)| relative_change(one.quantity, a.value, b.value)),
    });
    if let Some(mode) = one.mode {
        out["mode"] = json!(mode);
    }
    Some(out)
}

/// The rows as a table, the values under their steps' names.
fn table(rows: &[Value], step: &str, with: &str) -> Table {
    let texts = ["quantity", "mode", "unit"].map(String::from);
    let steps = [step.to_string(), format!("{step} at"), with.to_string(), format!("{with} at")];
    let changes = ["difference", "difference unit", "relative change"].map(String::from);
    let number = |v: Option<&Value>| v.and_then(Value::as_f64).map_or(Cell::Empty, Cell::Number);
    let text = |v: Option<&Value>| v.and_then(Value::as_str).map_or(Cell::Empty, |t| Cell::Text(t.to_string()));
    let at = |v: Option<&Value>| {
        ["node", "element"].iter().find_map(|what| Some(format!("{what} {}", v?.get(what)?.as_u64()?))).map_or(Cell::Empty, Cell::Text)
    };
    let cells = |r: &Value| {
        let (a, b) = (r.get("step"), r.get("with"));
        vec![
            text(r.get("quantity")),
            number(r.get("mode")),
            text(r.get("unit")),
            number(a.and_then(|a| a.get("value"))),
            at(a),
            number(b.and_then(|b| b.get("value"))),
            at(b),
            number(r.get("difference")),
            text(r.get("difference_unit")),
            number(r.get("relative_change")),
        ]
    };
    Table { header: texts.into_iter().chain(steps).chain(changes).collect(), rows: rows.iter().map(cells).collect() }
}

fn compare(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let with: String = super::req(p, "with")?;
    let with = step_for(s, &json!({"step": with}), Want::Any)?;
    let step = step_for(s, p, Want::Any)?;
    if step == with {
        return Err(EngineError::Params(format!("step `{step}` would be compared with itself: give two solved steps, `step` and `with`")));
    }
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)).transpose()?;
    let latest = |name: &str| s.latest_result(name).ok_or_else(|| EngineError::Params(format!("step `{name}` has no result; solve it")));
    let ((a, current), (b, with_current)) = (latest(&step)?, latest(&with)?);
    let (a, b) = (outcomes(a)?, outcomes(b)?);
    let ours: BTreeMap<_, &Outcome> = a.iter().map(|o| (o.key(), o)).collect();
    let theirs: BTreeMap<_, &Outcome> = b.iter().map(|o| (o.key(), o)).collect();
    let shared = a.iter().filter(|o| theirs.contains_key(&o.key())).count();
    let display = s.units();
    let rows: Vec<Value> = a
        .iter()
        .map(|o| (Some(o), theirs.get(&o.key()).copied()))
        .chain(b.iter().filter(|o| !ours.contains_key(&o.key())).map(|o| (None, Some(o))))
        .filter_map(|(a, b)| row(a, b, display))
        .collect();
    let mut warnings = Vec::new();
    for (name, current) in [(&step, current), (&with, with_current)] {
        if !current {
            warnings.push(format!("the result of step `{name}` is stale: the model changed since it was solved"));
        }
    }
    if shared == 0 {
        warnings.push(format!("steps `{step}` and `{with}` have no quantity in common"));
    }
    if let Some(path) = &path {
        fieldcraft_io::fs::write_output(std::path::Path::new(path), table(&rows, &step, &with).csv().as_bytes())?;
    }
    let mut reply =
        json!({"step": step, "with": with, "stale": !current, "with_stale": !with_current, "shared": shared, "rows": rows, "warnings": warnings});
    if let Some(path) = path {
        reply["path"] = json!(path);
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::solve::tests::cantilever;
    use fieldcraft_model::units::Preset;

    fn find<'a>(r: &'a Value, quantity: &str, mode: Option<u64>) -> &'a Value {
        let rows = r["rows"].as_array().unwrap();
        rows.iter().find(|x| x["quantity"] == quantity && x["mode"].as_u64() == mode).unwrap_or_else(|| panic!("{quantity} {mode:?}: {r}"))
    }

    fn close(v: &Value, want: f64) -> bool {
        v.as_f64().is_some_and(|v| (v - want).abs() <= 1e-6 * want.abs())
    }

    /// The cantilever's `Bend`, and `Double` with twice its load.
    fn doubled() -> Session {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.load.create", "params": {"name": "push2", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -2]}},
            {"command": "model.step.create", "params": {"name": "Double", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push2"]}},
            {"command": "solve.static", "params": {"step": "Bend"}},
            {"command": "solve.static", "params": {"step": "Double"}},
        ]))
        .unwrap();
        s
    }

    /// A linear model under twice the load has twice the displacement, stress and reaction.
    #[test]
    fn twice_the_load_doubles_a_linear_response() {
        let mut s = doubled();
        let solved = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let journal = s.journal.len();
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("compare.csv").to_string_lossy().into_owned();
        let r = s.execute("results.compare", &json!({"step": "Bend", "with": "Double", "path": path})).unwrap();
        assert_eq!(s.journal.len(), journal, "a query");
        for id in ["max_displacement", "max_von_mises", "reaction", "reaction_z"] {
            let row = find(&r, id, None);
            assert!(close(&row["relative_change"], 1.0), "{row}");
            assert!(close(&row["with"]["value"], 2.0 * row["step"]["value"].as_f64().unwrap()), "{row}");
            assert!(close(&row["difference"], row["step"]["value"].as_f64().unwrap()), "{row}");
        }
        // The numbers are the solve's own, and the reaction balances the unit load.
        for id in ["max_displacement", "max_von_mises"] {
            assert_eq!(find(&r, id, None)["step"], solved[id], "{id}");
        }
        assert!(close(&find(&r, "reaction_z", None)["step"]["value"], 1.0), "{r}");
        // Nothing pushes along X: a change against zero has no relative size.
        let x = find(&r, "reaction_x", None);
        assert!(x["step"]["value"] == 0.0 && x["difference"] == 0.0 && x["relative_change"].is_null(), "{x}");
        assert_eq!((r["stale"].as_bool(), r["with_stale"].as_bool()), (Some(false), Some(false)));
        assert_eq!(r["shared"].as_u64().map(|n| n as usize), r["rows"].as_array().map(Vec::len), "{r}");

        let csv = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines[0], "quantity,mode,unit,Bend,Bend at,Double,Double at,difference,difference unit,relative change");
        assert_eq!(lines.len(), 1 + r["rows"].as_array().unwrap().len());
        assert!(lines[1].starts_with("max_displacement,,mm,") && lines[1].contains(",node "), "{}", lines[1]);
    }

    /// f = √(k/m)/2π: four times the density halves every frequency. The first result is stale by
    /// then, and the second has two modes more.
    #[test]
    fn four_times_the_mass_halves_the_frequencies() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "solve.frequency", "params": {"step": "Modes"}},
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 4}},
            {"command": "model.step.create", "params": {"name": "Heavy", "procedure": {"type": "frequency", "modes": 6}, "boundary_conditions": ["clamp"]}},
            {"command": "solve.frequency", "params": {"step": "Heavy"}},
        ]))
        .unwrap();
        // The form offers the stale one too.
        use crate::schema::Collection;
        assert_eq!(s.names(Collection::SolvedStep), ["Heavy"]);
        for name in ["step", "with"] {
            let field = crate::cmd::forms::RESULTS_COMPARE.iter().find(|f| f.key == name).unwrap();
            let crate::schema::Kind::Ref(steps) = field.kind else { panic!("{name} is not a reference") };
            let mut steps = s.names(steps);
            steps.sort();
            assert_eq!(steps, ["Heavy", "Modes"], "{name}");
        }
        let r = s.execute("results.compare", &json!({"step": "Modes", "with": "Heavy"})).unwrap();
        assert!(close(&find(&r, "total_mass", None)["relative_change"], 3.0), "{r}");
        for mode in 1..=4 {
            assert!(close(&find(&r, "frequency", Some(mode))["relative_change"], -0.5), "{r}");
        }
        for mode in 5..=6 {
            let row = find(&r, "frequency", Some(mode));
            assert!(row["step"].is_null() && row["difference"].is_null() && row["with"]["value"].is_number(), "{row}");
        }
        assert_eq!((r["stale"].as_bool(), r["with_stale"].as_bool(), r["shared"].as_u64()), (Some(true), Some(false), Some(5)));
        assert!(r["warnings"][0].as_str().unwrap().contains("`Modes` is stale"), "{r}");
    }

    /// Small strains of a linear elastic plate pulled from rest: twice the force does four times the work,
    /// and stores four times the energy.
    #[test]
    fn twice_the_load_does_four_times_the_work() {
        let mut s = Session::default();
        let step = |name: &str, load: &str| {
            json!({"command": "model.step.create", "params": {
                "name": name, "procedure": {"type": "explicit_dynamic", "end_time": 2.0e-5, "dt_scale": 0.5, "output_interval": 5.0e-6},
                "boundary_conditions": ["fix_x", "fix_y"], "loads": [load]
            }})
        };
        let pull = |name: &str, force: f64| json!({"command": "model.load.create", "params": {"name": name, "type": "force", "target": {"set": "right"}, "vector": [force, 0, 0]}});
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [10, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [10, 10, 0]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 10, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "left", "nodes": [1, 4]}},
            {"command": "model.set.create", "params": {"name": "bottom", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "right", "nodes": [2, 3]}},
            {"command": "model.section.create", "params": {"name": "Plate", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 2}, "formulation": {"integration": "reduced"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix_x", "type": "displacement", "target": {"set": "left"}, "values": [0, null, null, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix_y", "type": "displacement", "target": {"set": "bottom"}, "values": [null, 0, null, null, null, null]}},
            pull("pull", 100.0),
            pull("pull2", 200.0),
            step("Once", "pull"),
            step("Twice", "pull2"),
            {"command": "solve.explicit", "params": {"step": "Once"}},
            {"command": "solve.explicit", "params": {"step": "Twice"}},
        ]))
        .unwrap();
        let r = s.execute("results.compare", &json!({"step": "Once", "with": "Twice"})).unwrap();
        // The strains are of the order of 1e-5: the response is linear to that.
        let near = |id: &str, want: f64| (find(&r, id, None)["relative_change"].as_f64().unwrap() - want).abs() < 1e-3;
        assert!(near("max_displacement", 1.0) && near("internal_energy", 3.0) && near("external_work", 3.0), "{r}");
        assert!(find(&r, "plastic_work", None)["relative_change"].is_null(), "{r}");
        assert_eq!(find(&r, "time", None)["unit"], "s");
    }

    /// 20 °C and 40 °C are 68 °F and 104 °F: 20 K, or 36 °F, apart, and no fraction of each other.
    #[test]
    fn temperatures_differ_by_degrees_and_have_no_relative_change() {
        let at = |kelvin: f64| Outcome::at_node("max_temperature", Quantity::Temperature, (7, kelvin));
        let (cold, hot) = (at(293.15), at(313.15));
        let r = row(Some(&cold), Some(&hot), &DisplaySystem::new(Preset::MmTonneS)).unwrap();
        assert!(close(&r["step"]["value"], 20.0) && close(&r["with"]["value"], 40.0) && close(&r["difference"], 20.0), "{r}");
        assert_eq!((r["unit"].as_str(), r["difference_unit"].as_str(), r["step"]["node"].as_u64()), (Some("°C"), Some("K"), Some(7)));
        assert!(r["relative_change"].is_null(), "{r}");
        let inches = Preset::ALL.into_iter().map(DisplaySystem::new).find(|d| d.symbol(Quantity::Temperature) == "°F").unwrap();
        let r = row(Some(&cold), Some(&hot), &inches).unwrap();
        assert!(close(&r["step"]["value"], 68.0) && close(&r["difference"], 36.0), "{r}");
    }

    /// Steps of different kinds are listed side by side; what cannot be compared is refused.
    #[test]
    fn unlike_steps_are_listed_and_bad_requests_refused() {
        let mut s = doubled();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let r = s.execute("results.compare", &json!({"step": "Bend", "with": "Modes"})).unwrap();
        assert_eq!(r["shared"], 0, "{r}");
        assert!(find(&r, "reaction", None)["with"].is_null() && find(&r, "frequency", Some(1))["step"].is_null(), "{r}");
        assert!(r["warnings"][0].as_str().unwrap().contains("no quantity in common"), "{r}");
        for p in [
            json!({}),
            json!({"step": "Bend"}),
            json!({"step": "Bend", "with": "Bend"}),
            json!({"step": "Bend", "with": "Nope"}),
            json!({"step": "Nope", "with": "Bend"}),
            json!({"step": "Bend", "with": 5}),
            json!({"step": [], "with": "Bend"}),
            json!({"step": "Bend", "with": "Double", "path": "/no/such/dir/x.csv"}),
        ] {
            assert!(s.execute("results.compare", &p).is_err(), "{p}");
        }
    }
}
