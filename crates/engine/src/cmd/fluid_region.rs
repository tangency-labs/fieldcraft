//! Fluid-region commands: a boundary row's faces, and the check of a finite-volume case (its cells, its
//! patches and the numbers its solver will need). The region's create, edit and delete are in `define`.

use fieldcraft_fv::Limits;
use fieldcraft_fv::step::{Solver, VISCOUS_NUMBER_LIMIT};
use fieldcraft_model::{GeometryRef, Model, RegionCondition, RegionLayer};
use serde_json::{Map, Value, json};

use super::{opt, req};
use crate::fv::case::{CONVECTIVE_NUMBER, DEFAULT_MACH, FvCase, PatchKind, SPEED_FACTOR, case as build_case, smallest_cell};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Bytes the CPU reference holds per hex cell (the case's and the solver's arrays, about 3 kB; see `fieldcraft_fv::Limits`).
const CPU_BYTES_PER_CELL: f64 = 3e3;

pub const FLUID_REGION_BOUNDARY: CommandSpec = CommandSpec {
    id: "model.fluid_region.boundary",
    label: "Region Boundary",
    params: r#"{"region": "Wake", "faces": [{"body": "Wake", "face": "left"}], "condition": {"type": "inflow", "velocity": [u, v, w], "gust": 0.05 (optional)} | {"type": "outflow", "pressure": 0} | {"type": "wall"} | {"type": "moving_wall", "velocity": [u, v, w]} | {"type": "rotating_wall", "spin": [x, y, z], "about": [x, y, z]}} — gives those faces the condition; they leave the rows that named them (a row left empty is dropped)"#,
    form: Some(super::forms::FLUID_REGION_BOUNDARY),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidRegion],
    run: fluid_region_boundary,
};

fn fluid_region_boundary(s: &mut Session, p: &Value) -> Result<Value> {
    let region: &str = req(p, "region")?;
    let faces: Vec<GeometryRef> = req(p, "faces")?;
    let condition: RegionCondition = req(p, "condition")?;
    s.model.set_fluid_region_boundary(region, faces, condition)?;
    let boundaries = s.model.fluid_region(region).map_or(0, |r| r.boundaries.len());
    Ok(json!({"region": region, "boundaries": boundaries}))
}

pub const FLUID_REGION_LAYER: CommandSpec = CommandSpec {
    id: "model.fluid_region.absorbing_layer",
    label: "Region Absorbing Layer",
    params: r#"{"region": "Wake", "face": {"body": "Wake", "face": "right"} (a flat inflow or outflow face), "width": 50 (how far it reaches from the face into the region; about the wavelength of the sound to absorb, for sound that meets it at an angle), "reflection": 0.01 (the fraction of a sound wave's amplitude it may send back, above 0 and below 1), "reference_velocity": [u, v, w] (outflow faces only: the far-field velocity it pulls toward), "remove": true (clears the face's layer; the other keys are then left out)} — an absorbing layer: within its width the flow is pulled toward the far field, so sound leaves instead of ringing between the boundaries (Israeli & Orszag 1981). The cells inside it are not physical flow: keep walls, probes and the wake you measure out of it. The CPU solves it; the GPU backend does not take it yet"#,
    form: Some(super::forms::FLUID_REGION_LAYER),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidRegion],
    run: fluid_region_layer,
};

fn fluid_region_layer(s: &mut Session, p: &Value) -> Result<Value> {
    let region: &str = req(p, "region")?;
    let face: GeometryRef = req(p, "face")?;
    let layer = if opt::<bool>(p, "remove")? == Some(true) {
        None
    } else {
        Some(RegionLayer {
            face: face.clone(),
            width: req(p, "width")?,
            reflection: req(p, "reflection")?,
            reference_velocity: opt(p, "reference_velocity")?,
        })
    };
    s.model.set_fluid_region_layer(region, &face, layer)?;
    let layers = s.model.fluid_region(region).map_or(0, |r| r.layers.len());
    Ok(json!({"region": region, "layers": layers}))
}

pub const FLUID_REGION_CHECK: CommandSpec = CommandSpec {
    id: "model.fluid_region.check",
    label: "Check Fluid Region",
    params: r#"{"step": "Flow" (a finite-volume step), "region": "Wake" (the first finite-volume step that names it), or {} (the first finite-volume step)} — the case's cells, patches, time step, start-up, memory and the dimensionless numbers the solver will meet; a case that cannot be built is a reply with `ok` false and its reason, not an error. Dimensional numbers are in `values` (SI in the model, converted for the reply) and a row with `of` names its key there."#,
    form: Some(super::forms::FLUID_REGION_CHECK),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidRegion],
    run: fluid_region_check,
};

/// The step a check reads: the named one, else the first finite-volume step (of the named region, when given).
fn checked_step(model: &Model, step: Option<String>, region: Option<String>) -> Result<String> {
    if let Some(step) = step {
        return Ok(step);
    }
    model
        .steps()
        .iter()
        .find(|s| s.procedure.fluid_region().is_some_and(|r| region.as_deref().is_none_or(|want| want == r)))
        .map(|s| s.name.clone())
        .ok_or_else(|| EngineError::Params("there is no finite-volume step to check: name one with `step` or `region`".into()))
}

/// How a reply row shows its number: its value, a key of `values` (a dimensional number), or nothing.
enum Shown {
    Number(f64),
    Of(&'static str),
    Nothing,
}

/// The rows and the dimensional values of a check's reply.
#[derive(Default)]
struct Report {
    rows: Vec<Value>,
    values: Map<String, Value>,
}

impl Report {
    fn row(&mut self, id: &'static str, label: impl Into<String>, shown: Shown, status: &'static str, note: impl Into<String>) {
        let mut row = json!({"id": id, "label": label.into(), "status": status, "note": note.into()});
        match shown {
            Shown::Number(v) => row["value"] = json!(v),
            Shown::Of(key) => row["of"] = json!(key),
            Shown::Nothing => {}
        }
        self.rows.push(row);
    }

    /// A dimensional number, SI in the model, converted by the reply's rules under `values`.
    fn quantity(&mut self, key: &'static str, value: f64) {
        self.values.insert(key.into(), json!(value));
    }

    fn error(&mut self, id: &'static str, label: &str, e: impl std::fmt::Display) {
        self.row(id, label, Shown::Nothing, "error", e.to_string());
    }
}

const OK: &str = "ok";
const WARN: &str = "warn";
const ERROR: &str = "error";

fn fluid_region_check(s: &mut Session, p: &Value) -> Result<Value> {
    let step = checked_step(&s.model, opt::<String>(p, "step")?, opt::<String>(p, "region")?)?;
    let region = s.model.step(&step).and_then(|st| st.procedure.fluid_region()).map(str::to_string);
    let limits = Limits::default();
    let c = match build_case(&s.model, &step, &limits) {
        Ok(c) => c,
        Err(e) => {
            let mut report = Report::default();
            report.error("case", "Case", e);
            return Ok(json!({"ok": false, "step": step, "region": region, "rows": report.rows}));
        }
    };
    let name = region.clone().ok_or_else(|| EngineError::Params(format!("step `{step}` names no fluid region")))?;
    let rg = s.model.fluid_region(&name).ok_or_else(|| EngineError::Params(format!("step `{step}` names no fluid region `{name}`")))?;
    let mach = rg.mach.unwrap_or(DEFAULT_MACH);
    let report = numbers(&c, mach, &limits);
    let ok = !report.rows.iter().any(|r| r["status"] == ERROR);
    Ok(json!({"ok": ok, "step": step, "region": name, "values": report.values, "rows": report.rows}))
}

/// The check's rows: the case's mesh and patches, then its time step, start-up and the solver's numbers.
/// `mach` is the region's Mach number, from which the flow speed follows (the sound speed is U / Ma).
fn numbers(c: &FvCase, mach: f64, limits: &Limits) -> Report {
    let mut r = Report::default();
    let mesh = &c.mesh;
    let cells = mesh.cells();
    r.row("cells", "Cells", Shown::Number(cells as f64), OK, "hex and wedge cells of the region");

    let volumes = mesh.volumes();
    let (lo, hi) = volumes.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    r.quantity("cell_volume_min", lo);
    r.quantity("cell_volume_max", hi);
    r.row("cell_volume_min", "Smallest cell volume", Shown::Of("cell_volume_min"), OK, "");
    r.row("cell_volume_max", "Largest cell volume", Shown::Of("cell_volume_max"), OK, "");

    let last = c.patches.len().wrapping_sub(1);
    for (i, patch) in c.patches.iter().enumerate() {
        let note = if i == last && patch.kind == PatchKind::Wall { "faces no row names are walls at rest" } else { "" };
        r.row("patch", format!("{}: {} faces", patch.name, patch.faces), Shown::Nothing, OK, note);
    }

    if !c.boundaries.layers().layers.is_empty() {
        let count = c.boundaries.layers().layers.len();
        r.row("absorbing_layers", "Absorbing layers", Shown::Number(count as f64), OK, "solved on the CPU; their cells are not physical flow");
    }

    match &c.two_dimensional {
        Some(two) => {
            r.quantity("depth", two.depth);
            r.row("two_dimensional", "Two-dimensional", Shown::Of("depth"), OK, "yes, with this depth");
        }
        None => r.row("two_dimensional", "Two-dimensional", Shown::Nothing, OK, "no"),
    }

    r.quantity("max_non_orthogonality", mesh.max_non_orthogonality());
    r.row("max_non_orthogonality", "Largest non-orthogonality", Shown::Of("max_non_orthogonality"), OK, "");

    let ratio = (0..cells)
        .filter_map(|cell| {
            let areas: Vec<f64> = mesh.faces_of(cell).iter().filter_map(|&f| mesh.faces().get(f as usize)).map(|f| norm(f.area)).collect();
            let largest = areas.iter().copied().fold(0.0_f64, f64::max);
            let smallest = areas.iter().copied().fold(f64::INFINITY, f64::min);
            (smallest > 0.0).then(|| largest / smallest)
        })
        .fold(0.0_f64, f64::max);
    r.row("face_area_ratio", "Largest face-area ratio of a cell", Shown::Number(ratio), OK, "largest face area over smallest");

    let speed = c.sound_speed.value * mach;
    if let Some(reference) = &c.reference {
        let reynolds = reference.speed * reference.length / c.fluid.viscosity;
        r.row("reynolds", "Reynolds number", Shown::Number(reynolds), OK, "U L / ν");
    }
    r.row("mach", "Mach number", Shown::Number(mach), OK, "U / c_s");
    r.quantity("sound_speed", c.sound_speed.value);
    r.row("sound_speed", "Sound speed", Shown::Of("sound_speed"), OK, c.sound_speed.rule);

    let dt = c.dt.value;
    r.quantity("time_step", dt);
    r.row("time_step", "Time step", Shown::Of("time_step"), OK, c.dt.rule);

    let h_min = smallest_cell(mesh);
    let convective = SPEED_FACTOR * speed * dt / h_min;
    let (status, note) = if convective > CONVECTIVE_NUMBER {
        (WARN, "above ½, outside the time step pair's stability region")
    } else {
        (OK, "the convective number, at most ½ for the time step pair")
    };
    r.row("convective_number", "Convective number", Shown::Number(convective), status, note);

    match Solver::viscous_time_step(mesh, &c.boundaries, &c.fluid) {
        Ok(limit) => {
            let viscous = dt / limit * VISCOUS_NUMBER_LIMIT;
            let status = if viscous > VISCOUS_NUMBER_LIMIT { ERROR } else { OK };
            r.row("viscous_number", "Viscous number", Shown::Number(viscous), status, "the solver refuses a step above its limit");
        }
        Err(e) => r.error("viscous_number", "Viscous number", e),
    }

    r.row("acoustic_courant", "Acoustic Courant number", Shown::Number(c.sound_speed.value * dt / h_min), OK, "the pressure is implicit");

    let initial = |_: [f64; 3]| (c.fluid.density, c.initial_velocity);
    match Solver::new(mesh, &c.boundaries, c.fluid, dt, &initial, limits) {
        Ok(solver) => {
            let (rho, sweeps) = solver.pressure_solve();
            r.row("pressure_rho", "Pressure solve: line bound ρ", Shown::Number(rho), OK, "");
            r.row("pressure_sweeps", "Pressure solve: sweeps per solve", Shown::Number(sweeps as f64), OK, "");
        }
        Err(e) => r.error("pressure_solve", "Pressure solve", e),
    }

    r.quantity("ramp", c.ramp.value);
    r.row("ramp", "Start-up ramp", Shown::Of("ramp"), OK, c.ramp.rule);
    r.quantity("end_time", c.end_time);
    r.row("end_time", "End time", Shown::Of("end_time"), OK, "");
    r.row("steps", "Time steps", Shown::Number((c.end_time / dt).ceil()), OK, "end time over the time step");
    r.row("memory", "Memory", Shown::Number(cells as f64 * CPU_BYTES_PER_CELL), OK, "CPU reference, bytes");
    r
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::{Fluid as ModelFluid, Material, Procedure, Step};
    use serde_json::json;

    const CORNERS: [[f64; 3]; 8] =
        [[0., 0., 0.], [4., 0., 0.], [4., 2., 0.], [0., 2., 0.], [0., 0., 0.1], [4., 0., 0.1], [4., 2., 0.1], [0., 2., 0.1]];

    /// A block `Wake` of the given corners (in the session's units): `front`/`back` on the thin direction, `left`/`right`
    /// along x, `bottom`/`top` along y, with air in the model.
    fn wake(system: &str, corners: [[f64; 3]; 8], divisions: [usize; 3]) -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({ "system": system })).unwrap();
        s.model
            .add_material("Air", Material { density: Some(1.2), fluid: Some(ModelFluid::Newtonian { viscosity: 1.8e-5 }), ..Material::default() })
            .unwrap();
        s.execute(
            "mesh.block",
            &json!({
                "body": "Wake", "kind": "hex8", "corners": corners, "divisions": divisions,
                "faces": {"1": "front", "2": "back", "3": "bottom", "4": "right", "5": "top", "6": "left"}
            }),
        )
        .unwrap();
        s
    }

    fn face(name: &str) -> Value {
        json!({"body": "Wake", "face": name})
    }

    /// A channel region `Wake` with an inflow on `left` (velocity `u`, in the session's units) and an outflow on `right`,
    /// and a finite-volume step `Flow`.
    fn channel(mut s: Session, u: f64) -> Session {
        s.execute(
            "model.fluid_region.create",
            &json!({
                "name": "Wake", "material": "Air",
                "boundaries": [
                    {"faces": [face("left")], "condition": {"type": "inflow", "velocity": [u, 0.0, 0.0]}},
                    {"faces": [face("right")], "condition": {"type": "outflow", "pressure": 0}}
                ]
            }),
        )
        .unwrap();
        s.model
            .add_step(
                Step::new(
                    "Flow",
                    Procedure::FluidFv(fieldcraft_model::steps::FluidFv {
                        domain: "Wake".into(),
                        end_time: 1.0,
                        time_step: None,
                        frames: 10,
                        frames_from: None,
                        ramp: None,
                        reference: None,
                        probes: vec![],
                        vorticity_range: None,
                    }),
                ),
                None,
            )
            .unwrap();
        s
    }

    fn row<'a>(reply: &'a Value, id: &str) -> &'a Value {
        reply["rows"].as_array().unwrap().iter().find(|r| r["id"] == id).unwrap()
    }

    /// A layer is set in the display units, checked, solved by the CPU, and removed; a wall takes none.
    #[test]
    fn a_region_takes_absorbing_layers() {
        let mm = CORNERS.map(|c| c.map(|x| 1000.0 * x));
        let mut s = channel(wake("mm-t-s-N-MPa", mm, [8, 4, 1]), 1000.0);
        let set = json!({"region": "Wake", "face": face("right"), "width": 1000, "reflection": 0.01, "reference_velocity": [1000, 0, 0]});
        assert_eq!(s.execute("model.fluid_region.absorbing_layer", &set).unwrap(), json!({"region": "Wake", "layers": 1}));
        let layer = s.model.fluid_region("Wake").unwrap().layers[0].clone();
        assert!((layer.width - 1.0).abs() < 1e-12 && (layer.reference_velocity.unwrap()[0] - 1.0).abs() < 1e-12, "{layer:?}");
        let wall = json!({"region": "Wake", "face": face("top"), "width": 100, "reflection": 0.01});
        assert!(s.execute("model.fluid_region.absorbing_layer", &wall).is_err());
        let check = s.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        assert_eq!(check["ok"], true, "{check}");
        assert_eq!(row(&check, "absorbing_layers")["value"], 1.0);
        let solved = s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        assert_eq!(solved["backend"], "cpu", "{solved}");
        s.execute("model.fluid_region.absorbing_layer", &json!({"region": "Wake", "face": face("right"), "remove": true})).unwrap();
        assert!(s.model.fluid_region("Wake").unwrap().layers.is_empty());
    }

    /// One face on `right` with a corner off its plane: its centre and its mean normal say nothing, its corners do.
    #[test]
    fn a_layer_on_a_warped_face_is_refused() {
        let mut s = channel(wake("m-kg-s-N-Pa", CORNERS, [8, 4, 2]), 1.0);
        let set = json!({"region": "Wake", "face": face("right"), "width": 1, "reflection": 0.01, "reference_velocity": [1, 0, 0]});
        s.execute("model.fluid_region.absorbing_layer", &set).unwrap();
        let check = |s: &mut Session| s.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        let flat = check(&mut s);
        assert_eq!(flat["ok"], true, "{flat}");
        let corner = CORNERS[6];
        let near = |x: [f64; 3]| (0..3).all(|k| (x[k] - corner[k]).abs() < 1e-9);
        let label = s.model.nodes().iter().find(|(_, n)| near(n.xyz)).map(|(l, _)| *l).unwrap();
        s.model.set_node(label, [corner[0] + 0.05, corner[1], corner[2]]).unwrap();
        let warped = check(&mut s);
        assert!(warped["ok"] == false && warped.to_string().contains("needs a flat face"), "{warped}");
    }

    #[test]
    fn a_fluid_region_is_made_edited_and_deleted_by_commands() {
        let mut s = wake("m-kg-s-N-Pa", CORNERS, [8, 4, 1]);
        s.execute(
            "model.fluid_region.create",
            &json!({
                "name": "Wake", "material": "Air",
                "boundaries": [
                    {"faces": [face("left")], "condition": {"type": "inflow", "velocity": [1.0, 0.0, 0.0]}},
                    {"faces": [face("right")], "condition": {"type": "outflow", "pressure": 0}}
                ]
            }),
        )
        .unwrap();
        s.execute(
            "model.fluid_region.edit",
            &json!({
                "name": "Wake", "material": "Air",
                "boundaries": [
                    {"faces": [face("left")], "condition": {"type": "inflow", "velocity": [1.0, 0.0, 0.0]}},
                    {"faces": [face("right")], "condition": {"type": "outflow", "pressure": 0}},
                    {"faces": [face("top")], "condition": {"type": "moving_wall", "velocity": [0.5, 0.0, 0.0]}}
                ]
            }),
        )
        .unwrap();
        let reply =
            s.execute("model.fluid_region.boundary", &json!({"region": "Wake", "faces": [face("left")], "condition": {"type": "wall"}})).unwrap();
        assert_eq!(reply["boundaries"], 3, "the inflow row is dropped: its only face is a wall now");
        let rows = &s.model.fluid_region("Wake").unwrap().boundaries;
        assert!(rows.iter().all(|r| !matches!(r.condition, RegionCondition::Inflow { .. })));

        s.model
            .add_step(
                Step::new(
                    "Flow",
                    Procedure::FluidFv(fieldcraft_model::steps::FluidFv {
                        domain: "Wake".into(),
                        end_time: 1.0,
                        time_step: None,
                        frames: 10,
                        frames_from: None,
                        ramp: None,
                        reference: None,
                        probes: vec![],
                        vorticity_range: None,
                    }),
                ),
                None,
            )
            .unwrap();
        assert!(s.execute("model.fluid_region.delete", &json!({"name": "Wake"})).is_err(), "a region a step names is kept");
        s.model.remove_step("Flow").unwrap();
        s.execute("model.fluid_region.delete", &json!({"name": "Wake"})).unwrap();
        assert!(s.model.fluid_region("Wake").is_none());
    }

    #[test]
    fn the_fluid_region_check_reports_its_numbers() {
        let mut s = channel(wake("m-kg-s-N-Pa", CORNERS, [8, 4, 1]), 1.0);
        let reply = s.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        assert_eq!(reply["ok"], true, "{reply}");
        assert_eq!(row(&reply, "cells")["value"].as_f64(), Some(32.0));
        assert!((reply["values"]["depth"].as_f64().unwrap() - 0.1).abs() < 1e-12);
        let dt_note = row(&reply, "time_step")["note"].as_str().unwrap();
        assert!(dt_note == "viscous limit" || dt_note == "convective limit", "{dt_note}");
        // U = 1 m/s, L = 2 m (the walls across the flow), ν = μ / ρ = 1.5e-5 m²/s.
        let reynolds = row(&reply, "reynolds")["value"].as_f64().unwrap();
        assert!((reynolds - 2.0 / 1.5e-5).abs() / reynolds < 1e-12, "Re {reynolds}");
        assert!(row(&reply, "pressure_sweeps")["value"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn a_check_of_a_broken_case_says_why() {
        let mut s = wake("m-kg-s-N-Pa", CORNERS, [8, 4, 1]);
        s.execute(
            "model.fluid_region.create",
            &json!({"name": "Wake", "material": "Air", "boundaries": [{"faces": [face("right")], "condition": {"type": "outflow", "pressure": 0}}]}),
        )
        .unwrap();
        s.model
            .add_step(
                Step::new(
                    "Flow",
                    Procedure::FluidFv(fieldcraft_model::steps::FluidFv {
                        domain: "Wake".into(),
                        end_time: 1.0,
                        time_step: None,
                        frames: 10,
                        frames_from: None,
                        ramp: None,
                        reference: None,
                        probes: vec![],
                        vorticity_range: None,
                    }),
                ),
                None,
            )
            .unwrap();
        let reply = s.execute("model.fluid_region.check", &json!({})).unwrap();
        assert_eq!(reply["ok"], false);
        let rows = reply["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 1, "{reply}");
        assert_eq!(rows[0]["status"], "error");
        assert!(rows[0]["note"].as_str().unwrap().contains("Wake"), "{reply}");
    }

    #[test]
    fn region_numbers_are_in_display_units() {
        // The same channel in millimetres (inflow 150 mm/s on a block 4000 × 2000 × 100 mm) and in metres.
        let scale = |c: [[f64; 3]; 8], k: f64| c.map(|p| p.map(|x| x * k));
        let mut mm = channel(wake("mm-t-s-N-MPa", scale(CORNERS, 1000.0), [8, 4, 1]), 150.0);
        let mut si = channel(wake("m-kg-s-N-Pa", CORNERS, [8, 4, 1]), 0.15);
        let region = mm.model.fluid_region("Wake").unwrap();
        let RegionCondition::Inflow { velocity, .. } = region.boundaries[0].condition else { panic!("an inflow row") };
        assert!((velocity[0] - 0.15).abs() < 1e-12, "the model holds SI: {velocity:?}");
        let reply_mm = mm.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        let reply_si = si.execute("model.fluid_region.check", &json!({"step": "Flow"})).unwrap();
        let dt_mm = reply_mm["values"]["time_step"].as_f64().unwrap();
        let dt_si = reply_si["values"]["time_step"].as_f64().unwrap();
        assert!((dt_mm - dt_si).abs() / dt_si < 1e-9, "the time step is in seconds: {dt_mm} vs {dt_si}");
        assert!((reply_mm["values"]["depth"].as_f64().unwrap() - 100.0).abs() < 1e-9, "the depth is in millimetres");
    }
}
