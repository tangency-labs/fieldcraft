//! `solve.acoustic_modes`: the acoustic natural frequencies of the fluid in a cavity
//! ([`fieldcraft_solver::acoustic`]).

use fieldcraft_solver::{AcousticInput, solve_acoustic_modes};
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

const DEFAULT_MODES: usize = 6;
/// Most nodes whose pressure one reply gives.
const MAX_NODES: usize = 1000;

pub const ACOUSTIC_MODES: CommandSpec = CommandSpec {
    id: "solve.acoustic_modes",
    label: "Acoustic Modes",
    params: r#"{"sound_speed": 343000, "modes": 6, "set": "Air", "open": ["Mouth"], "nodes": [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "threads": 8} — the acoustic natural frequencies of a cavity: a room, a tank, a pipe, a car's cabin. The solid elements of `set` (every solid element when left out) are the fluid, at rest and with one speed of sound `sound_speed` (air at 20 °C 343 m/s, water 1482 m/s); its faces are rigid walls, but for the sets of faces (or nodes) in `open`, where the pressure is zero. Needs a mesh, and no material, section or step. Replies with `modes`, lowest first: the `frequency`, the `wavelength` at it, `nodes_per_wavelength` over the longest element edge (10 keep linear elements within about 2 %), the `peak` node, where the pressure is largest, and the `pressure` at each of `nodes` as a share of the peak's, negative where it is out of phase; `uniform`, the closed parts of the cavity, each of which also has a uniform pressure at 0 Hz that is left out; and the fluid's `volume`. Nothing is stored"#,
    form: Some(super::forms::SOLVE_ACOUSTIC_MODES),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run: run_acoustic,
};

fn run_acoustic(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let input = AcousticInput {
        sound_speed: req(p, "sound_speed")?,
        modes: opt(p, "modes")?.unwrap_or(DEFAULT_MODES),
        region: opt(p, "set")?,
        open: opt(p, "open")?.unwrap_or_default(),
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_acoustic_modes(model, &input, &limits))?;
    let places = nodes
        .iter()
        .map(|n| {
            // The cavity's nodes are in ascending order.
            let at = r.nodes.binary_search(n);
            at.map(|i| (*n, i)).map_err(|_| EngineError::invalid("nodes", format!("node {n} is not in the fluid")))
        })
        .collect::<Result<Vec<_>>>()?;
    let modes: Vec<Value> = r
        .modes
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let pressure: Vec<Value> =
                places.iter().map(|(node, at)| json!({"node": node, "pressure": m.pressure.get(*at).copied().unwrap_or(0.0)})).collect();
            // The first of the largest.
            let peak =
                m.pressure.iter().zip(&r.nodes).fold((0.0_f64, None), |best, (p, n)| if p.abs() > best.0 { (p.abs(), Some(*n)) } else { best });
            json!({
                "mode": i + 1,
                "frequency": m.frequency,
                "wavelength": m.wavelength,
                "nodes_per_wavelength": m.nodes_per_wavelength,
                "peak": peak.1,
                "nodes": pressure,
            })
        })
        .collect();
    Ok(json!({
        "modes": modes,
        "uniform": r.uniform,
        "volume": r.volume,
        "equations": r.stats.equations,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pipe 1 m long and 50 mm square, its faces across named.
    fn pipe() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [1000, 0, 0], [1000, 50, 0], [0, 50, 0], [0, 0, 50], [1000, 0, 50], [1000, 50, 50], [0, 50, 50]]);
        let block = json!({"body": "Pipe", "kind": "hex20", "corners": corners, "divisions": [12, 1, 1], "faces": {"4": "mouth"}});
        s.execute("mesh.block", &block).unwrap();
        s.execute("model.set.create", &json!({"name": "Mouth", "geometry": [{"body": "Pipe", "face": "mouth"}]})).unwrap();
        s
    }

    /// A pipe closed at one end and open at the other sounds at a quarter wave, c/4L, in the units
    /// typed, with no material, section or step; closed at both, at half a wave.
    #[test]
    fn a_pipe_sounds_at_a_quarter_wave() {
        let mut s = pipe();
        let before = s.model.clone();
        let closed_end = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let r = s.execute("solve.acoustic_modes", &json!({"sound_speed": 343000, "modes": 2, "open": ["Mouth"], "nodes": [closed_end]})).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-3, "{v} vs {want}");
        near(&r["modes"][0]["frequency"], 343.0 / 4.0);
        near(&r["modes"][1]["frequency"], 3.0 * 343.0 / 4.0);
        near(&r["modes"][0]["wavelength"], 4000.0);
        near(&r["modes"][0]["nodes"][0]["pressure"], 1.0);
        near(&r["volume"], 2.5e6);
        assert_eq!((&r["uniform"], &r["warnings"]), (&json!(0), &json!([])));
        assert!(r["modes"][0]["peak"].is_u64(), "{r}");
        let r = s.execute("solve.acoustic_modes", &json!({"sound_speed": "343 m/s", "modes": 1})).unwrap();
        near(&r["modes"][0]["frequency"], 343.0 / 2.0);
        assert_eq!(r["uniform"], json!(1));
        assert_eq!(s.model, before);
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = pipe();
        assert!(s.execute("solve.acoustic_modes", &json!({"modes": 1})).is_err());
        for (key, bad) in [
            ("sound_speed", json!(0)),
            ("sound_speed", json!(-343)),
            ("sound_speed", json!("fast")),
            ("modes", json!(0)),
            ("modes", json!(1_000_000)),
            ("set", json!("none")),
            ("open", json!(["none"])),
            ("open", json!("Mouth and more")),
            ("nodes", json!([4_000_000])),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = json!({"sound_speed": 343000, "modes": 1});
            p[key] = bad.clone();
            assert!(s.execute("solve.acoustic_modes", &p).is_err(), "{key}: {bad}");
        }
        assert!(Session::default().execute("solve.acoustic_modes", &json!({"sound_speed": 343000})).is_err());
    }
}
