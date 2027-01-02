//! `solve.acoustic_modes`: the acoustic natural frequencies of the fluid in a cavity
//! ([`fieldcraft_solver::acoustic`]). `solve.acoustic_response`: the sound its moving walls make
//! ([`fieldcraft_solver::acoustic_response`]). `solve.vibroacoustic`: a vibrating structure and the
//! sound in the fluid it touches ([`fieldcraft_solver::vibroacoustic`]).

use fieldcraft_model::Spacing;
use fieldcraft_model::units::radians_to_degrees;
use fieldcraft_solver::harmonic::amplitude_and_phase;
use fieldcraft_solver::{
    AcousticInput, AcousticResponseInput, Lining, MovingWall, VibroacousticInput, solve_acoustic_modes, solve_acoustic_response, solve_vibroacoustic,
};
use serde::Deserialize;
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
    let nodes = asked_nodes(p)?;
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

/// The reference of sound pressure levels in air, 20 µPa (ISO 1683:2015).
const REFERENCE_PRESSURE: f64 = 2e-5;

pub const ACOUSTIC_RESPONSE: CommandSpec = CommandSpec {
    id: "solve.acoustic_response",
    label: "Acoustic Response",
    params: r#"{"sound_speed": "343 m/s", "density": "1.2 kg/m³", "start_hz": 50, "stop_hz": 500, "points"?: 46, "spacing"?: "linear|log", "moving": [{"set": "Cone", "velocity": "10 mm/s"}], "linings"?: [{"set": "Foam", "resistance": 2, "reactance"?: -0.5}], "set"?: "Air", "open"?: ["Mouth"], "nodes"?: [5], "reference_pressure"?: "20e-6 Pa", "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the steady sound that moving walls make in a cavity, at each frequency of a sweep: a loudspeaker in its box, a shaking panel of a cabin, a piston in a duct. The solid elements of `set` (every solid element when left out) are the fluid, at rest, of one `sound_speed` and `density` (air at 20 °C 343 m/s and 1.2 kg/m³). Each of `moving` is a set of faces whose velocity along their normal has the amplitude `velocity`, into the fluid (negative: half a turn out of phase). Each of `linings` is a set of faces that absorb, by their specific impedance: the pressure on them over the velocity into them, in units of the fluid's density times its sound speed, `resistance` in phase with the velocity and `reactance` a quarter turn ahead of it (a mass positive, a spring negative); 1 and 0 take a wave at right angles whole, which is also how to end a duct that goes on. The sets of faces (or nodes) in `open` have zero pressure, and every other face is a rigid wall. Needs a mesh, and no material, section or step. Replies with `response`, one entry a frequency: the `rms_pressure` over time and the volume and its `level` in dB re `reference_pressure` (null for no sound), the `peak` amplitude and its node, the mean `power` the moving walls put in and that each lining has `absorbed` (their sum equals it), and for each of `nodes` the `amplitude`, the `phase` in degrees ahead of the walls' velocity and the `level`; and the fluid's `volume`. Nothing is stored"#,
    form: Some(super::forms::SOLVE_ACOUSTIC_RESPONSE),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run: run_response,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MovingRow {
    set: String,
    velocity: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LiningRow {
    set: String,
    resistance: f64,
    #[serde(default)]
    reactance: f64,
}

fn moving_walls(rows: Vec<MovingRow>) -> Vec<MovingWall> {
    rows.into_iter().map(|w| MovingWall { set: w.set, velocity: w.velocity }).collect()
}

fn linings(p: &Value) -> Result<Vec<Lining>> {
    let rows: Vec<LiningRow> = opt(p, "linings")?.unwrap_or_default();
    Ok(rows.into_iter().map(|l| Lining { set: l.set, resistance: l.resistance, reactance: l.reactance }).collect())
}

fn asked_nodes(p: &Value) -> Result<Vec<u32>> {
    match p.get("nodes") {
        None | Some(Value::Null) => Ok(Vec::new()),
        Some(_) => labels(p, "nodes", MAX_NODES),
    }
}

/// The level in dB of a root mean square pressure over the reference of `p`; none for silence.
fn levels(p: &Value) -> Result<impl Fn(f64) -> Option<f64>> {
    let reference: f64 = opt(p, "reference_pressure")?.unwrap_or(REFERENCE_PRESSURE);
    if !(reference.is_finite() && reference > 0.0) {
        return Err(EngineError::invalid("reference_pressure", "must be above zero"));
    }
    Ok(move |rms: f64| (rms > 0.0).then(|| 20.0 * (libm::log10(rms) - libm::log10(reference))))
}

fn run_response(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let level = levels(p)?;
    let start_hz: f64 = req(p, "start_hz")?;
    let input = AcousticResponseInput {
        sound_speed: req(p, "sound_speed")?,
        density: req(p, "density")?,
        start_hz,
        stop_hz: opt(p, "stop_hz")?.unwrap_or(start_hz),
        points: opt(p, "points")?.unwrap_or(1),
        spacing: opt::<Spacing>(p, "spacing")?.unwrap_or_default(),
        region: opt(p, "set")?,
        open: opt(p, "open")?.unwrap_or_default(),
        moving: moving_walls(req(p, "moving")?),
        linings: linings(p)?,
        nodes: asked_nodes(p)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_acoustic_response(model, &input, &limits))?;
    let response: Vec<Value> = r
        .frames
        .iter()
        .map(|f| {
            let nodes: Vec<Value> = input
                .nodes
                .iter()
                .zip(&f.pressure)
                .map(|(node, [re, im])| {
                    let (amplitude, phase) = amplitude_and_phase(*re, *im);
                    json!({"node": node, "amplitude": amplitude, "phase": radians_to_degrees(phase), "level": level(amplitude / 2f64.sqrt())})
                })
                .collect();
            json!({
                "frequency": f.frequency,
                "rms_pressure": f.rms,
                "level": level(f.rms),
                "peak": {"node": f.peak.0, "value": f.peak.1},
                "power": f.power,
                "absorbed": f.absorbed,
                "nodes": nodes,
            })
        })
        .collect();
    Ok(json!({
        "response": response,
        "volume": r.volume,
        "equations": r.stats.equations,
        "warnings": r.warnings,
    }))
}

pub const VIBROACOUSTIC: CommandSpec = CommandSpec {
    id: "solve.vibroacoustic",
    label: "Vibroacoustic Response",
    params: r#"{"step"?: "Shake", "sound_speed": "1482 m/s", "density": "998 kg/m³", "set"?: "Water", "moving"?: [{"set": "Source", "velocity": "10 mm/s"}], "linings"?: [{"set": "Far", "resistance": 1, "reactance"?: 0}], "open"?: ["Surface"], "nodes"?: [5], "reference_pressure"?: "1e-6 Pa", "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the steady vibration of a structure and the sound in the still fluid it touches, solved together at each frequency of a harmonic step (the only one when `step` is left out): a panel that radiates, a tank full of water, the sound a wall lets through. The step has the sweep and the structure's loads (each F cos(ωt + φ)), supports and damping, as for solve.harmonic. The solid elements of `set` (every solid element without a section when left out) are the fluid, of one `sound_speed` and `density`; they are in no section, and share the nodes of whole element faces with the structure's solids or shells where the two touch. There the pressure pushes the structure and the structure moves the fluid. The fluid's other faces are rigid walls, but for `moving` (a given velocity along the normal, into the fluid), `linings` (specific impedance, as for solve.acoustic_response; 1 and 0 end a fluid that goes on) and `open` (zero pressure). Loads and boundary conditions act on the structure alone. Replies with `response`, one entry a frequency: the largest `displacement` and its node, the `rms_pressure` over time and the fluid's volume and its `level` in dB re `reference_pressure` (null for no sound), the `peak` pressure amplitude and its node, the mean `power` the loads and moving walls put in, which the structure's damping (`damped`) and each lining (`absorbed`) take, and for each of `nodes` its `displacement` (null off the structure), the `amplitude` and `phase` along X, Y and Z, and its `pressure` (null off the fluid) with `amplitude`, `phase` and `level`, the phases in degrees; and the fluid's `volume` and the `wetted_area` where it touches the structure. Nothing is stored"#,
    form: Some(super::forms::SOLVE_VIBROACOUSTIC),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_vibroacoustic,
};

fn run_vibroacoustic(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let level = levels(p)?;
    let step: Option<String> = opt(p, "step")?;
    let input = VibroacousticInput {
        sound_speed: req(p, "sound_speed")?,
        density: req(p, "density")?,
        region: opt(p, "set")?,
        open: opt(p, "open")?.unwrap_or_default(),
        moving: moving_walls(opt(p, "moving")?.unwrap_or_default()),
        linings: linings(p)?,
        nodes: asked_nodes(p)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_vibroacoustic(model, step.as_deref(), &input, &limits))?;
    let polar = |[re, im]: [f64; 2]| {
        let (amplitude, phase) = amplitude_and_phase(re, im);
        (amplitude, radians_to_degrees(phase))
    };
    let response: Vec<Value> = r
        .frames
        .iter()
        .map(|f| {
            let nodes: Vec<Value> = input
                .nodes
                .iter()
                .zip(&f.nodes)
                .map(|(node, x)| {
                    let motion = x.displacement.map(|u| u.map(polar));
                    let pressure = x.pressure.map(polar);
                    json!({
                        "node": node,
                        "displacement": motion.map(|u| json!({"amplitude": u.map(|(a, _)| a), "phase": u.map(|(_, phase)| phase)})),
                        "pressure": pressure.map(|(a, phase)| json!({"amplitude": a, "phase": phase, "level": level(a / 2f64.sqrt())})),
                    })
                })
                .collect();
            json!({
                "frequency": f.frequency,
                "displacement": {"node": f.displacement.0, "value": f.displacement.1},
                "rms_pressure": f.rms,
                "level": level(f.rms),
                "peak": {"node": f.peak.0, "value": f.peak.1},
                "power": f.power,
                "damped": f.damped,
                "absorbed": f.absorbed,
                "nodes": nodes,
            })
        })
        .collect();
    Ok(json!({
        "step": r.step,
        "response": response,
        "volume": r.volume,
        "wetted_area": r.wetted_area,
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

    /// The far end moving and the mouth matched, a travelling wave: ρcv = 1.2 · 343 · 0.01 Pa of
    /// amplitude everywhere, in MPa, 103.3 dB, and all the power absorbed, in mW.
    #[test]
    fn a_matched_pipe_carries_a_travelling_wave() {
        let mut s = pipe();
        let mut faces = Vec::new();
        for (label, e) in s.model.elements() {
            for face in 1..=e.kind.faces().len() as u8 {
                let nodes = s.model.face_nodes(fieldcraft_model::ElementFace { element: *label, face }).unwrap();
                if nodes.iter().all(|n| s.model.node(*n).unwrap().xyz[0] == 0.0) {
                    faces.push(json!({"element": label, "face": face}));
                }
            }
        }
        assert_eq!(faces.len(), 1);
        s.execute("model.set.create", &json!({"name": "Piston", "faces": faces})).unwrap();
        let before = s.model.clone();
        let piston = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let good = json!({"sound_speed": "343 m/s", "density": "1.2 kg/m³", "start_hz": 100, "stop_hz": 200, "points": 2, "nodes": [piston],
            "moving": [{"set": "Piston", "velocity": "10 mm/s"}], "linings": [{"set": "Mouth", "resistance": 1}]});
        let r = s.execute("solve.acoustic_response", &good).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-3, "{v} vs {want}");
        let amplitude = 1.2 * 343.0 * 0.01;
        assert_eq!(r["response"].as_array().unwrap().len(), 2);
        let last = &r["response"][1];
        near(&last["frequency"], 200.0);
        near(&last["nodes"][0]["amplitude"], amplitude * 1e-6);
        assert!(last["nodes"][0]["phase"].as_f64().unwrap().abs() < 0.1, "{last}");
        let level = 20.0 * (amplitude / 2f64.sqrt() / 2e-5).log10();
        near(&last["level"], level);
        near(&last["nodes"][0]["level"], level);
        let watts = 0.5 * amplitude * 0.01 * 0.05 * 0.05;
        near(&last["power"], watts * 1e3);
        near(&last["absorbed"][0], watts * 1e3);
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("sound_speed", json!(0)),
            ("density", json!(0)),
            ("start_hz", json!(-1)),
            ("stop_hz", json!(10)),
            ("points", json!(0)),
            ("points", json!(1_000_000)),
            ("spacing", json!("cubic")),
            ("moving", json!([])),
            ("moving", json!([{"set": "none", "velocity": 1}])),
            ("moving", json!([{"set": "Piston"}])),
            ("linings", json!([{"set": "Mouth", "resistance": -1}])),
            ("linings", json!([{"set": "Mouth", "resistance": 0}])),
            ("set", json!("none")),
            ("open", json!(["none"])),
            ("nodes", json!([4_000_000])),
            ("reference_pressure", json!(0)),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.acoustic_response", &p).is_err(), "{key}: {bad}");
        }
    }

    /// A metal block 100 mm long pushed at one end, and 900 mm of water behind it that goes on. Well
    /// below the block's first resonance it is a mass m on ρc, per area: v = P/(iωm + ρc).
    #[test]
    fn a_pushed_block_radiates_into_water() {
        let mut s = Session::default();
        let mut run = |command: &str, p: Value| s.execute(command, &p).unwrap();
        let block = |body: &str, a: f64, b: f64, cells: usize, faces: Value| {
            let corners = json!([[a, 0, 0], [b, 0, 0], [b, 50, 0], [a, 50, 0], [a, 0, 50], [b, 0, 50], [b, 50, 50], [a, 50, 50]]);
            json!({"body": body, "kind": "hex20", "corners": corners, "divisions": [cells, 1, 1], "faces": faces})
        };
        run("mesh.block", block("Metal", 0.0, 100.0, 2, json!({"6": "push"})));
        run("mesh.block", block("Water", 100.0, 1000.0, 9, json!({"4": "far"})));
        for (name, geometry) in [
            ("Metal", json!({"body": "Metal"})),
            ("Water", json!({"body": "Water"})),
            ("Push", json!({"body": "Metal", "face": "push"})),
            ("Far", json!({"body": "Water", "face": "far"})),
        ] {
            run("model.set.create", json!({"name": name, "geometry": [geometry]}));
        }
        run(
            "model.material.create",
            json!({"name": "Alloy", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0}, "density": "2700 kg/m³"}),
        );
        run("model.section.create", json!({"name": "block", "set": "Metal", "material": "Alloy", "kind": {"type": "solid"}}));
        let held = json!([null, 0, 0, null, null, null]);
        run("model.boundary_condition.create", json!({"name": "guide", "type": "displacement", "target": {"set": "Metal"}, "values": held}));
        run("model.load.create", json!({"name": "push", "type": "pressure", "set": "Push", "magnitude": "1000 Pa"}));
        let procedure = json!({"type": "harmonic", "start_hz": 50, "stop_hz": 100, "points": 2});
        run("model.step.create", json!({"name": "Shake", "procedure": procedure, "boundary_conditions": ["guide"], "loads": ["push"]}));
        let node =
            |s: &Session, x: f64| *s.model.nodes().iter().find(|(_, n)| (n.xyz[0] - x).abs() < 1e-9 && n.xyz[1] == 0.0 && n.xyz[2] == 0.0).unwrap().0;
        let (pushed, wet, far) = (node(&s, 0.0), node(&s, 0.1), node(&s, 1.0));
        let before = s.model.clone();
        let good = json!({"sound_speed": "1482 m/s", "density": "998 kg/m³", "linings": [{"set": "Far", "resistance": 1}],
            "nodes": [pushed, wet, far], "reference_pressure": "1e-6 Pa"});
        let r = s.execute("solve.vibroacoustic", &good).unwrap();
        assert_eq!(s.model, before);
        assert_eq!((&r["step"], &r["warnings"]), (&json!("Shake"), &json!([])));
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 2e-3, "{v} vs {want}");
        let last = &r["response"][1];
        near(&last["frequency"], 100.0);
        let (omega, z) = (std::f64::consts::TAU * 100.0, 998.0 * 1482.0);
        let v = 1000.0 / libm::hypot(omega * 270.0, z);
        // In mm, MPa and mW.
        near(&last["nodes"][0]["displacement"]["amplitude"][0], v / omega * 1e3);
        assert_eq!(last["nodes"][0]["pressure"], Value::Null);
        near(&last["nodes"][1]["pressure"]["amplitude"], v * z * 1e-6);
        near(&last["nodes"][2]["pressure"]["amplitude"], v * z * 1e-6);
        near(&last["nodes"][2]["pressure"]["level"], 20.0 * (v * z / 2f64.sqrt() / 1e-6).log10());
        assert_eq!(last["nodes"][2]["displacement"], Value::Null);
        near(&last["power"], 0.5 * z * v * v * 0.0025 * 1e3);
        near(&last["absorbed"][0], 0.5 * z * v * v * 0.0025 * 1e3);
        near(&r["wetted_area"], 2500.0);
        near(&r["volume"], 900.0 * 2500.0);

        for (key, bad) in [
            ("step", json!("none")),
            ("sound_speed", json!(0)),
            ("density", json!(-1)),
            ("set", json!("none")),
            ("set", json!("Metal")),
            ("moving", json!([{"set": "Push", "velocity": 1}])),
            ("linings", json!([{"set": "Far", "resistance": -1}])),
            ("open", json!(["none"])),
            ("nodes", json!([4_000_000])),
            ("reference_pressure", json!(0)),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.vibroacoustic", &p).is_err(), "{key}: {bad}");
        }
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
