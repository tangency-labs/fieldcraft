//! `solve.charged_particles`: electrons and ions through the field between conductors and coils
//! ([`fieldcraft_solver::beam`]).

use fieldcraft_solver::beam::{ATOMIC_MASS, ELECTRON_MASS, ELEMENTARY_CHARGE, MAX_STEPS, PROTON_MASS};
use fieldcraft_solver::{BeamInput, Coil, Fate, Particle, Source, Start, Track, solve_beam};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use super::electrostatic::{field, states};
use super::solve::{limits, threads, with_threads};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most points of a path one reply gives.
const MAX_PATH: usize = 1000;

pub const CHARGED_PARTICLES: CommandSpec = CommandSpec {
    id: "solve.charged_particles",
    label: "Charged Particles",
    params: r#"{"conductors": [{"set": "Cathode", "potential": 0}, {"set": "Anode", "potential": "10 kV"}], "dielectrics"?: [{"set": "Insulator", "material": "PTFE"}], "particle"?: "electron" | "proton" | "ion", "atomic_mass"?: 39.95, "charge_number"?: 1, "sources": [{"position": [0, 1, 0], "direction": [0, 1, 0], "voltage": "1 V"}, {"set": "Emitter"}], "magnetic_field"?: [0, 0, "1 mT"], "coils"?: [{"center": [0, 50, 0], "axis"?: [0, 1, 0], "radius": 20, "current": "500 A"}], "section"?: "solid" | "plane" | "axisymmetric", "thickness"?: "10 mm", "set"?: "Gap", "steps_per_element": 20, "max_steps": 100000, "path_points": 0, "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the flights of electrons, protons or ions (`atomic_mass` in atomic mass units and `charge_number` in elementary charges, 1 when left out) through the electrostatic field between `conductors`, which with `dielectrics`, `section`, `thickness` and `set` are as for solve.electrostatic, and a magnetic field: a uniform `magnetic_field` and that of thin circular `coils` in vacuum, `current` being the ampere-turns about `axis` (Y when left out). Each of `sources` sends one particle from a `position` in the vacuum that is meshed, or one from the middle of each face (edge of a section) of `set`, along `direction` (straight off the surface when left out) with the speed a fall through `voltage` gives (0 when left out: at rest). In a section the particles move in space, round the Y axis or along Z. Relativistic; every particle on its own: no space charge. A flight ends on a conductor, a dielectric or the mesh's boundary, or after `max_steps`. The reply gives each particle's start and end, what it ended `on` (conductor, dielectric, boundary, still, flying or lost) and its set, the time, the velocity, its kinetic energy as a voltage and up to `path_points` points of its path; the count and mean voltage on each set; and `energy_error`, the largest difference between the energy a particle gained and the potential it fell through. Nothing is stored. Theory: Boris (1970), Birdsall & Langdon (1991), Jackson (1999)"#,
    form: Some(super::forms::SOLVE_CHARGED_PARTICLES),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SourceRow {
    position: Option<[f64; 3]>,
    set: Option<String>,
    direction: Option<[f64; 3]>,
    voltage: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CoilRow {
    center: [f64; 3],
    axis: Option<[f64; 3]>,
    radius: f64,
    current: f64,
}

fn particle(p: &Value) -> Result<Particle> {
    named_particle(opt::<String>(p, "particle")?.as_deref(), opt(p, "atomic_mass")?, opt(p, "charge_number")?)
}

/// A particle by its name, and an ion by its mass and its charge number.
pub(super) fn named_particle(name: Option<&str>, mass: Option<f64>, number: Option<i32>) -> Result<Particle> {
    let known = |charge: f64, m: f64| match (mass, number) {
        (None, None) => Ok(Particle { charge: charge * ELEMENTARY_CHARGE, mass: m }),
        (Some(_), _) => Err(EngineError::invalid("atomic_mass", "only an ion has one")),
        _ => Err(EngineError::invalid("charge_number", "only an ion has one")),
    };
    match name {
        None | Some("electron") => known(-1.0, ELECTRON_MASS),
        Some("proton") => known(1.0, PROTON_MASS),
        Some("ion") => {
            let mass = mass.filter(|m| *m > 0.0).ok_or_else(|| EngineError::invalid("atomic_mass", "an ion needs its mass, above 0"))?;
            let number = number.unwrap_or(1);
            if number == 0 {
                return Err(EngineError::invalid("charge_number", "an ion has a charge"));
            }
            Ok(Particle { charge: f64::from(number) * ELEMENTARY_CHARGE, mass: mass * ATOMIC_MASS })
        }
        Some(other) => Err(EngineError::invalid("particle", format!("must be electron, proton or ion, not `{other}`"))),
    }
}

/// A whole number from `least` to `most`.
pub(super) fn count(p: &Value, key: &str, default: usize, least: usize, most: usize) -> Result<usize> {
    let n = opt::<usize>(p, key)?.unwrap_or(default);
    if (least..=most).contains(&n) { Ok(n) } else { Err(EngineError::invalid(key, format!("must be {least} to {most}, got {n}"))) }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let sources = req::<Vec<SourceRow>>(p, "sources")?
        .into_iter()
        .map(|r| {
            let start = match (r.position, r.set) {
                (Some(x), None) => Start::Point(x),
                (None, Some(set)) => Start::Surface(set),
                _ => return Err(EngineError::invalid("sources", "each needs a position or a set, and not both")),
            };
            Ok(Source { start, direction: r.direction, voltage: r.voltage.unwrap_or(0.0) })
        })
        .collect::<Result<Vec<_>>>()?;
    let coils = opt::<Vec<CoilRow>>(p, "coils")?
        .unwrap_or_default()
        .into_iter()
        .map(|c| Ok(Coil::new(c.center, c.axis.unwrap_or([0.0, 1.0, 0.0]), c.radius, c.current)?))
        .collect::<Result<Vec<_>>>()?;
    let input = BeamInput {
        field: field(p)?,
        particle: particle(p)?,
        sources,
        magnetic: opt(p, "magnetic_field")?.unwrap_or([0.0; 3]),
        coils,
        steps_per_element: opt(p, "steps_per_element")?.unwrap_or(20.0),
        max_steps: count(p, "max_steps", 100_000, 1, MAX_STEPS)?,
        path_points: count(p, "path_points", 0, 0, MAX_PATH)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_beam(model, &input, &limits))?;
    let ended = |t: &Track| -> (&'static str, Option<&str>) {
        match t.fate {
            Fate::Conductor(i) => ("conductor", input.field.conductors.get(i).map(|c| c.set.as_str())),
            Fate::Dielectric(i) => ("dielectric", input.field.dielectrics.get(i).map(|d| d.set.as_str())),
            Fate::Boundary => ("boundary", None),
            Fate::Still => ("still", None),
            Fate::Flying => ("flying", None),
            Fate::Lost => ("lost", None),
        }
    };
    let particles: Vec<Value> = r
        .tracks
        .iter()
        .map(|t| {
            let (on, set) = ended(t);
            let mut row = Map::new();
            row.insert("start".into(), json!(t.start));
            row.insert("end".into(), json!(t.end));
            row.insert("on".into(), json!(on));
            if let Some(set) = set {
                row.insert("set".into(), json!(set));
            }
            row.insert("time".into(), json!(t.time));
            row.insert("velocity".into(), json!(t.velocity));
            row.insert("voltage".into(), json!(t.voltage));
            if !t.path.is_empty() {
                row.insert("path".into(), json!(t.path));
            }
            Value::Object(row)
        })
        .collect();
    // A set can be both a conductor and a dielectric: it is reported once.
    let sets: std::collections::BTreeSet<&String> =
        input.field.conductors.iter().map(|c| &c.set).chain(input.field.dielectrics.iter().map(|d| &d.set)).collect();
    let landed: Vec<Value> = sets
        .into_iter()
        .filter_map(|set| {
            let voltages: Vec<f64> = r.tracks.iter().filter(|t| ended(t).1 == Some(set.as_str())).map(|t| t.voltage).collect();
            let mean = voltages.iter().sum::<f64>() / voltages.len() as f64;
            (!voltages.is_empty()).then(|| json!({"set": set, "count": voltages.len(), "voltage": mean}))
        })
        .collect();
    Ok(json!({
        "conductors": states(&input.field, &r.field),
        "particles": particles,
        "landed": landed,
        "energy_error": r.tracks.iter().map(|t| t.energy_error).fold(0.0, f64::max),
        "equations": r.field.stats.equations,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An electron and an ion between plates 10 mm apart.
    #[test]
    fn particles_cross_a_gap() {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]]);
        let edges = json!([{"corners": [2, 3], "name": "right"}, {"corners": [1, 4], "name": "left"}]);
        s.execute("mesh.block", &json!({"body": "Gap", "kind": "quad4", "corners": corners, "divisions": [4, 2], "edges": edges})).unwrap();
        for name in ["left", "right"] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Gap", "edge": name}]})).unwrap();
        }
        let before = s.model.clone();
        let p = json!({"conductors": [{"set": "left", "potential": 0}, {"set": "right", "potential": "2 kV"}], "section": "plane",
            "sources": [{"set": "left"}, {"position": [5, 5, 0], "direction": [0, 1, 0], "voltage": "10 V"}], "path_points": 20});
        let r = s.execute("solve.charged_particles", &p).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 2e-3, "{v} vs {want}");
        let all = r["particles"].as_array().unwrap();
        assert_eq!(all.len(), 3, "{r}");
        for t in all {
            assert_eq!((&t["on"], &t["set"]), (&json!("conductor"), &json!("right")), "{t}");
            near(&t["end"][0], 10.0);
        }
        near(&all[0]["voltage"], 2000.0);
        near(&all[2]["voltage"], 1010.0);
        // Not relativistic but for a part in a thousand: mm/s in the reply.
        let speed = (2.0 * ELEMENTARY_CHARGE * 2000.0 / ELECTRON_MASS).sqrt();
        assert!((all[0]["velocity"][0].as_f64().unwrap() / (1e3 * speed) - 1.0).abs() < 5e-3, "{r}");
        near(&all[0]["time"], 0.02 / speed);
        let path = all[0]["path"].as_array().unwrap();
        assert!(path.len() > 5 && path.len() <= 20 && path.last() == Some(&all[0]["end"]), "{path:?}");
        assert_eq!(r["landed"][0]["count"], json!(3));
        assert!(r["energy_error"].as_f64().unwrap() < 1e-3, "{r}");

        // A positive ion goes the other way; a strong field across it turns an electron back.
        let mut ion = p.clone();
        ion["particle"] = json!("ion");
        ion["atomic_mass"] = json!(39.95);
        ion["sources"] = json!([{"position": [5, 5, 0]}]);
        let r = s.execute("solve.charged_particles", &ion).unwrap();
        assert_eq!(r["particles"][0]["set"], json!("left"), "{r}");
        near(&r["particles"][0]["voltage"], 1000.0);
        let mut turned = p.clone();
        turned["magnetic_field"] = json!([0, 0, "50 mT"]);
        turned["sources"] = json!([{"set": "left"}]);
        let r = s.execute("solve.charged_particles", &turned).unwrap();
        assert!(r["particles"].as_array().unwrap().iter().all(|t| t["set"] != json!("right")), "{r}");
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("sources", json!([])),
            ("sources", json!([{}])),
            ("sources", json!([{"set": "left", "position": [1, 1, 0]}])),
            ("sources", json!([{"position": [50, 1, 0]}])),
            ("sources", json!([{"position": [5, 1, 0], "voltage": 5}])),
            ("sources", json!([{"set": "left", "voltage": -5}])),
            ("particle", json!("muon")),
            ("particle", json!("ion")),
            ("atomic_mass", json!(4)),
            ("charge_number", json!(2)),
            ("coils", json!([{"center": [0, 0, 0], "radius": 0, "current": 1}])),
            ("coils", json!([{"center": [0, 0, 0], "axis": [0, 0, 0], "radius": 1, "current": 1}])),
            ("magnetic_field", json!([1])),
            ("steps_per_element", json!(0)),
            ("max_steps", json!(0)),
            ("path_points", json!(1)),
            ("path_points", json!(1001)),
            ("conductors", json!([])),
            ("max_dofs", json!(3)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.charged_particles", &p).is_err(), "{key}: {bad}");
        }
    }
}
