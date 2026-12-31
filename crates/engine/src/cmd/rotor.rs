//! `solve.rotor`: the whirl modes of a rotating shaft over its speed, with their damping, their
//! direction and the critical speeds ([`fieldcraft_solver::rotor`]).

use fieldcraft_solver::rotor::{MAX_ORBIT_NODES, MAX_SPEEDS};
use fieldcraft_solver::{RotorInput, solve_rotor};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const ROTOR: CommandSpec = CommandSpec {
    id: "solve.rotor",
    label: "Rotor Dynamics (Campbell)",
    params: r#"{"step": "Modes", "rotating": "shaft", "axis": {"point": [0, 0, 0], "direction": [1, 0, 0]}, "speeds": {"from": 0, "to": 1000, "count": 41}, "modes": 6, "basis": 24, "orders": [1, 2], "operating": {"from": 300, "to": 400}, "nodes": [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "max_result_values": 50000000, "threads": 8} — natural frequencies of a shaft that rotates, with the gyroscopic moments of its beams and point masses, over a range of speeds on the supports of a frequency step: the data of a Campbell diagram. `rotating` is the set of round Timoshenko beams and point masses that spin about the axis, right-handed; everything else stands still. Dashpots to parts that stand still damp the modes. Speeds are angular velocities (`"3000 rpm"` works). Replies with `speeds`; `modes`, each a mode followed over the speeds with its damped `frequency`, `damping` ratio (negative: it grows) and `whirl` (`forward`, `backward` or `none`; null at rest), and per node of `nodes` its `orbits`, half the length and width of the ellipse relative to the rotor's largest (width negative against the spin); `critical_speeds` where a frequency meets an order of the speed, with their `margin` to the operating range; `unstable`, the first speed at which each growing mode does; and `basis_change`, how far the frequencies move between two thirds of the modes at rest and all of them. Nothing is stored"#,
    form: Some(super::forms::SOLVE_ROTOR),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_rotor,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct AxisParams {
    #[serde(default)]
    point: [f64; 3],
    direction: [f64; 3],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SpeedParams {
    #[serde(default)]
    from: f64,
    to: f64,
    #[serde(default = "default_count")]
    count: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RangeParams {
    from: f64,
    to: f64,
}

const DEFAULT_COUNT: usize = 41;
const DEFAULT_MODES: usize = 6;

fn default_count() -> usize {
    DEFAULT_COUNT
}

/// `count` equal steps from the first speed to the last, both met exactly.
fn speeds(p: &SpeedParams) -> Result<Vec<f64>> {
    if !(1..=MAX_SPEEDS).contains(&p.count) {
        return Err(EngineError::invalid("speeds", format!("`count` must be 1 to {MAX_SPEEDS}, got {}", p.count)));
    }
    // One speed skips the solver's check that they rise.
    if p.from > p.to {
        return Err(EngineError::invalid("speeds", "`from` is the lowest speed: it cannot be above `to`"));
    }
    if p.count == 1 {
        return Ok(vec![p.to]);
    }
    let last = (p.count - 1) as f64;
    Ok((0..p.count)
        .map(|i| {
            let t = i as f64 / last;
            p.from * (1.0 - t) + p.to * t
        })
        .collect())
}

fn run_rotor(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let axis: AxisParams = req(p, "axis")?;
    let input = RotorInput {
        rotating: req(p, "rotating")?,
        point: axis.point,
        direction: axis.direction,
        speeds: speeds(&req(p, "speeds")?)?,
        modes: opt(p, "modes")?.unwrap_or(DEFAULT_MODES),
        basis: opt(p, "basis")?,
        orders: opt(p, "orders")?.unwrap_or_else(|| vec![1.0]),
        operating: opt::<RangeParams>(p, "operating")?.map(|r| [r.from, r.to]),
        nodes: match p.get("nodes") {
            None | Some(Value::Null) => Vec::new(),
            Some(_) => labels(p, "nodes", MAX_ORBIT_NODES)?,
        },
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_rotor(model, step.as_deref(), &input, &limits))?;
    let modes: Vec<Value> = r
        .curves
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let each = |f: &dyn Fn(&fieldcraft_solver::RotorPoint) -> Value| -> Vec<Value> {
                c.points.iter().map(|q| q.as_ref().map_or(Value::Null, f)).collect()
            };
            let mut mode = json!({
                "mode": i + 1,
                "frequency": each(&|q| json!(q.frequency)),
                "damping": each(&|q| json!(q.damping)),
                "whirl": each(&|q| json!(q.whirl)),
            });
            if !input.nodes.is_empty()
                && let Some(m) = mode.as_object_mut()
            {
                m.insert("orbits".into(), json!(each(&|q| json!(q.orbits))));
            }
            mode
        })
        .collect();
    let unstable: Vec<Value> = r
        .curves
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            let (speed, q) = r.speeds.iter().zip(&c.points).find_map(|(speed, q)| q.as_ref().filter(|q| q.unstable).map(|q| (speed, q)))?;
            Some(json!({"mode": i + 1, "speed": speed, "frequency": q.frequency}))
        })
        .collect();
    let critical: Vec<Value> = r
        .critical
        .iter()
        .map(|c| json!({"mode": c.curve + 1, "order": c.order, "speed": c.speed, "frequency": c.frequency, "whirl": c.whirl, "margin": c.margin}))
        .collect();
    Ok(json!({
        "step": r.step,
        "speeds": r.speeds,
        "modes": modes,
        "critical_speeds": critical,
        "unstable": unstable,
        "diverges_at": r.diverges_at,
        "polar_inertia": r.polar_inertia,
        "basis": r.basis,
        "basis_change": r.basis_change,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A disk that only tilts, on springs: I_d ω² ∓ I_p Ω ω − k = 0. A hair of a shaft, 10⁻¹¹ as stiff,
    /// gives its node rotations.
    fn session(units: &str) -> Session {
        let mut s = Session::default();
        for (id, p) in [
            ("model.units", json!({"system": "m-kg-s-N-Pa"})),
            ("mesh.node.add", json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})),
            ("mesh.node.add", json!({"label": 2, "xyz": [0.01, 0.0, 0.0]})),
            ("mesh.element.add", json!({"label": 1, "kind": "beam2", "nodes": [1, 2]})),
            ("model.set.create", json!({"name": "disk", "nodes": [1]})),
            ("model.set.create", json!({"name": "far", "nodes": [2]})),
            ("model.set.create", json!({"name": "shaft", "nodes": [1, 2], "elements": [1]})),
            ("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}, "density": 1.0})),
            (
                "model.section.create",
                json!({
                    "name": "shaft", "set": "shaft", "material": "Steel",
                    "kind": {"type": "beam", "profile": {"type": "circle", "radius": 1e-5}, "orientation": [0.0, 0.0, 1.0]}
                }),
            ),
            ("model.mass.create", json!({"name": "disk", "target": {"set": "disk"}, "mass": 1.0, "inertia": [0.2, 0.12, 0.12, 0.0, 0.0, 0.0]})),
            ("model.spring.create", json!({"name": "ky", "type": "spring", "first": {"set": "disk"}, "direction": {"dof": 5}, "stiffness": 5e4})),
            ("model.spring.create", json!({"name": "kz", "type": "spring", "first": {"set": "disk"}, "direction": {"dof": 6}, "stiffness": 5e4})),
            (
                "model.boundary_condition.create",
                json!({"name": "pin", "type": "displacement", "target": {"set": "disk"}, "values": [0.0, 0.0, 0.0, 0.0, null, null]}),
            ),
            ("model.boundary_condition.create", json!({"name": "far", "type": "fixed", "target": {"set": "far"}})),
            (
                "model.step.create",
                json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["pin", "far"], "loads": []}),
            ),
            ("model.units", json!({"system": units})),
        ] {
            s.execute(id, &p).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        s
    }

    fn params() -> Value {
        json!({
            "rotating": "shaft", "axis": {"direction": [1.0, 0.0, 0.0]}, "speeds": {"to": "6000 rpm", "count": 3}, "modes": 2, "nodes": [1],
            "operating": {"from": "5000 rpm", "to": "6000 rpm"},
        })
    }

    #[test]
    fn a_tilting_disk_splits_and_has_one_critical_speed() {
        let (polar, across, k) = (0.2_f64, 0.12_f64, 5e4_f64);
        let top = 200.0 * std::f64::consts::PI;
        let whirling = |sense: f64| {
            let g = sense * polar * top;
            (g + (g * g + 4.0 * across * k).sqrt()) / (2.0 * across) / std::f64::consts::TAU
        };
        let mut s = session("m-kg-s-N-Pa");
        let r = s.execute("solve.rotor", &params()).unwrap();
        let at = |i: usize| r["modes"][i]["frequency"][2].as_f64().unwrap();
        let (low, high) = (at(0).min(at(1)), at(0).max(at(1)));
        assert!((low / whirling(-1.0) - 1.0).abs() < 1e-9, "{low}");
        assert!((high / whirling(1.0) - 1.0).abs() < 1e-9, "{high}");
        assert!(r["modes"][0]["whirl"][0].is_null());
        assert_eq!(r["modes"][0]["orbits"][2][0]["node"], json!(1));
        // With I_p > I_d only the backward whirl meets the 1× line: ω² (I_d + I_p) = k.
        let critical = r["critical_speeds"].as_array().unwrap();
        assert_eq!(critical.len(), 1, "{critical:?}");
        let speed = critical[0]["speed"].as_f64().unwrap();
        assert!((speed / (k / (across + polar)).sqrt() - 1.0).abs() < 1e-9, "{speed}");
        assert_eq!(critical[0]["whirl"], json!("backward"));
        assert!(critical[0]["margin"].as_f64().unwrap() > 0.0);
        assert_eq!(r["unstable"], json!([]));

        // The same machine in millimetres and milliseconds.
        let mut other = session("mm-kg-ms-kN-GPa");
        let o = other.execute("solve.rotor", &params()).unwrap();
        let ms = o["critical_speeds"][0]["speed"].as_f64().unwrap();
        assert!((ms * 1e3 / speed - 1.0).abs() < 1e-9, "{ms} rad/ms");
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = session("m-kg-s-N-Pa");
        for (key, bad) in [
            ("rotating", json!("nothing")),
            ("rotating", Value::Null),
            ("axis", json!({"direction": [0.0, 0.0, 0.0]})),
            ("axis", json!({"direction": [1.0, 0.0]})),
            ("speeds", json!({"to": -1.0})),
            ("speeds", json!({"from": 5.0, "to": 5.0})),
            ("speeds", json!({"to": 1.0, "count": 0})),
            ("speeds", json!({"to": 1.0, "count": 1_000_000_000})),
            ("modes", json!(0)),
            ("modes", json!(100_000)),
            ("basis", json!(1)),
            ("orders", json!([-1.0])),
            ("operating", json!({"from": 2.0, "to": 1.0})),
            ("nodes", json!([77])),
        ] {
            let mut p = params();
            p[key] = bad.clone();
            assert!(s.execute("solve.rotor", &p).is_err(), "{key}: {bad}");
        }
    }
}
