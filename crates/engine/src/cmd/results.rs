//! `results.*`: what the results display shows (deformed shape, contours, mode shapes,
//! animation; a fluid step's slice, coloured obstacles and streamlines) and reaction sums. The display is session state ([`ResultsView`]): these
//! commands are not edits, so they are not journalled or undone; `results.view.save` is the one that writes into the model (its step's saved range).

use crate::schema::ProblemKind;
use serde_json::{Value, json};

use super::{fluid_forces, opt, xyz};
use crate::flow::{Axis, FlowView, MAX_STREAMLINE_STEPS, MAX_STREAMLINES, Oblique, SliceView, StreamlineView, symmetry_position};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, MAX_BANDS, MIN_BANDS, ResultsView};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const DEFORMED: CommandSpec = CommandSpec {
    id: "results.deformed",
    label: "Deformed Shape",
    params: r#"{"step": "Load", "show": true, "scale": "auto"} — shows a solved step's deformed shape (`show: false` the undeformed mesh); `scale` is a factor (0 draws the undeformed shape, so a sequence from 0 swings it out) or "auto" (the largest displacement drawn a tenth of the model's size); `step` defaults to the step shown or the first solved one"#,
    form: Some(super::forms::DEFORMED),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::DisplacementResult],
    run: deformed,
};

pub const CONTOUR: CommandSpec = CommandSpec {
    id: "results.contour",
    label: "Contours",
    params: r#"{"step": "Load", "field": "von_mises", "bands": 12, "range"?: {"min"?: 0, "max"?: 80} | "auto"} — contours of a nodal field: displacement, displacement_x/y/z, velocity (explicit and fluid steps), pressure (fluid steps), temperature (thermal frames), wall_heat_flux (signed face average on thermal fluid obstacles), von_mises, safety_factor (initial yield strength divided by nodal von Mises stress; static mesh results, dimensionless), max/mid/min_principal, stress_xx/yy/zz/xy/xz/yz (stresses for static steps), equivalent_plastic_strain (plastic materials: nonlinear static steps, averaged at the nodes over the plastic elements, in a frame when the step's output requests plastic_strain; explicit frames), contact_pressure, contact_gap, contact_status (0 open, 1 closed or stick, 2 slip), contact_shear, contact_slip (friction; nonlinear static steps with contact, at the contacts' secondary surfaces), amplitude, amplitude_x/y/z, phase_x/y/z (radians), displacement_imag_x/y/z (harmonic steps, at the frequency shown; their displacement fields are the real part, the response at phase 0), fatigue_log_life, fatigue_damage, fatigue_safety_factor (linear static steps with a fatigue assessment, model.fatigue.set: log₁₀ of the life in cycles or blocks, Miner damage per cycle or block, safety factor against the endurance limit; infinite life drawn in the top band); "none" turns them off; 2 to 24 bands; `range` clamps the legend (a bound left out, null or "auto" follows the field; values above `max` are drawn in the over colour), kept until the field changes. `contour.left_out` says how many beams a stress, a safety factor or a fatigue field leaves out"#,
    form: Some(super::forms::CONTOUR),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: contour,
};

pub const MODES: CommandSpec = CommandSpec {
    id: "results.modes",
    label: "Mode Shapes",
    params: r#"{"step": "Modes", "mode": 1} — shows a mode shape of a solved frequency step (from 1) and lists every mode's frequency"#,
    form: Some(super::forms::MODES),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::ModalResult],
    run: modes,
};

pub const ANIMATE: CommandSpec = CommandSpec {
    id: "results.animate",
    label: "Animate",
    params: r#"{"on": true} — plays a visible imported PVD by its recorded times, or animates native shape and contours: a mode swings through positive and negative amplitudes, a linear static result interpolates a proportional load from zero to full and back with a fixed legend; absolute temperatures are unchanged. Nonlinear steps play their converged increments, each with its own stress and contact fields; explicit or fluid steps play their recorded fields in order"#,
    form: Some(super::forms::ANIMATE),
    kind: CommandKind::Session,
    requires: &[Requirement::AnimationSource],
    run: animate,
};

pub const FRAME: CommandSpec = CommandSpec {
    id: "results.frame",
    label: "Field Frame",
    params: r#"{"step": "Impact", "frame": 3, "time": 0.002} — shows a field frame of a solved explicit or fluid step, by index from 0 or the frame nearest a time (neither: the last), or of a nonlinear static step (one per converged increment, `time` its load factor), or a harmonic step's frequency (one frame per frequency of its sweep, by `frame`; the reply's `frames` lists them). The shape and recorded contours follow the frame: a nonlinear frame's stresses and contact pressure, gap, status, shear and slip are those of its own converged increment (a frame keeps its stress only when the step's `output` requests stress, and frames past the step's field cap, 30 million values, keep displacements only, showing no stress or contact contours; the complete final frame always has the final fields)"#,
    form: Some(super::forms::FRAME),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: frame,
};

pub const REACTIONS: CommandSpec = CommandSpec {
    id: "results.reactions",
    label: "Reaction Sums",
    params: r#"{"step": "Load", "sets": ["root"], "about": [0, 0, 0], "frame": 3} — reaction force and moment (about the point) summed over each node set, and over the whole model, with the moments that held rotations of shells and beams carry; `reference_points` lists the supports held at a reference point and `ground` the springs and elastic connectors to the ground, by name, with the force they hold the model with (from their stiffness as it is now, so refused when the model changed since the solve); the total includes both; moments are taken on the deformed model in a step with nonlinear geometry, else on the undeformed one; of an axisymmetric model (`axisymmetric`) X is the radial force summed round the circumference, not a net force, and the only moment is the torque about Y; `sets` (none or empty) defaults to the sets the step's boundary conditions hold; `frame` (nonlinear static steps, from 0 as in results.frame; default the final state) reads the reactions of that converged increment and adds its `load_factor` (solve.history gives every frame's sums at once). A step solved on a grid (solve.static.grid) keeps the force of each supported face: each set (of faces of the solved body) sums its faces' forces with their count as `faces`, with no moment, and `about` and `frame` are refused"#,
    form: Some(super::forms::REACTIONS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::StressResult],
    run: reactions,
};

pub const EXPORT_VTU: CommandSpec = CommandSpec {
    id: "results.export.vtu",
    label: "Export VTU",
    params: r#"{"step": "Load", "path": "out.vtu" | "out.vti" | "out.pvd", "mode": 1, "frames": "all|last", "encoding": "ascii|binary", "slice": false} — writes a solved step as VTK XML unstructured grids for ParaView: the mesh (points in node label order, cells in element label order, arrays `node_label` and `element_label`), the step's nodal fields as point data and per-element fields as cell data. Static: displacement, rotation (with shells or beams), reaction, stress (6 components in VTK order XX, YY, ZZ, XY, YZ, XZ), von_mises, temperature (coupled steps); nonlinear static: displacement per frame, with stress and von_mises when the step's `output` requests stress and, with a plastic material, plastic_strain (the equivalent plastic strain averaged at the nodes over the plastic elements) and cell plastic_strain_max (the largest at each element's integration points) when it requests plastic_strain, the final fields on the last; frequency: mode_shape, with mode, frequency and eigenvalue as field data; explicit: displacement and velocity per frame, cell stress, plastic_strain, damage, eroded; heat: temperature per frame, heat_flux on the last. Point array `has_result` is 0 at nodes the step has no values for (written as 0, as are values that are not finite). A `.vtu` path writes one state (the last frame, or `mode`, default 1); a `.pvd` path writes every frame or mode (`frames: "last"` only the last) as `out_0000.vtu`, … beside it and the collection listing each with its time (load factor, mode number). `encoding` ascii (default) or binary (inline base64). Finite-volume steps write their cells (velocity, pressure and vorticity per frame; `.pvd` frames); with `slice: true` the slice `results.slice` shows instead, as triangles with those fields averaged at the nodes and interpolated onto the plane as point data (without the hidden cells; whole when a section view cuts the picture). Fluid steps on a lattice write their grid as VTK image data, a `.vti` path (one frame, the last) or `out_0000.vti`, … beside a `.pvd`, with cell arrays velocity, pressure, solid (1 in cells that are not fluid, where velocity and pressure are 0) and, when the frames have them, temperature, fill and density. Replies {files, bytes, points, cells}"#,
    form: Some(super::forms::EXPORT_VTU),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: export_vtu,
};

pub const EXPORT_CSV: CommandSpec = CommandSpec {
    id: "results.export.csv",
    label: "Export Results (CSV)",
    params: r#"{"what": "probe" | "reactions", "path": "tip.csv", "step": "Load", …} — writes probe or reaction results as a CSV file (RFC 4180, a header line, numbers in shortest round-trip form); the other parameters are solve.probe's (`nodes`, `at` or `set`, `mode`, `frame`) or results.reactions' (`sets`, `about`). Probe: a row per node with node, x, y, z and the quantities the step has; reactions: a row per set, reference point and spring or connector to the ground, a total row and an applied row. Replies with the path, rows, columns, step and units"#,
    form: Some(super::forms::EXPORT_CSV),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: export_csv,
};

pub const SLICE: CommandSpec = CommandSpec {
    id: "results.slice",
    label: "Flow Slice",
    params: r#"{"step": "Flow", "field": "velocity" | "pressure" | "temperature" | "vorticity", "axis": "x" | "y" | "z" | "none", "position": 20 | "auto", "origin": [x, y, z], "normal": [nx, ny, nz], "frame": 10} — shows a fluid step's field (velocity magnitude, gauge pressure or temperature when its frames carry heat, banded with the legend as results.contour sets it) on a slice through the domain normal to `axis`, at `position` along it (inside the domain; "auto" or left out with a new axis: the symmetry plane along `axis` (its first cell layer, the low one when both faces are symmetry), else the domain's middle); "none" hides the slice; `frame` from 0 (left out: the one shown, at first the last); what is left out stays as shown. A fluid step is first shown with velocity on a slice normal to the horizontal axis across the flow, on its symmetry plane when the domain has one along that axis, else through the middle. The reply's `contour.range` (and the legend's Max/Min) is the max over interior fluid cells; the open-boundary layers are excluded, convective outlets too, because a wake reaching a uniform pressure outlet distorts the last layer. A finite-volume step's slice cuts its hexahedra and wedges on the plane, coloured by the field averaged at the nodes (velocity, pressure or vorticity; the legend is the one its mesh faces have, over every node), and takes the faces of the cells away while it shows; first shown when asked for, normal to the horizontal axis across the flow through the middle of the cells. It may lie on a plane of any direction: `normal`, through `origin` (left out: the origin shown, at first the middle of the cells), in place of `axis` and `position`; the reply's `slice` is then {origin, normal} with the unit normal. `results.export.vtu` with `slice` writes it"#,
    form: Some(super::forms::SLICE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::FlowResult],
    run: slice,
};

pub const SURFACE: CommandSpec = CommandSpec {
    id: "results.surface",
    label: "Flow on Surfaces",
    params: r#"{"step": "Flow", "show": true, "field"?: "velocity" | "pressure" | "temperature" | "wall_heat_flux", "frame"?: 10} — colours a fluid step's obstacles (the part drawn) by the field shown, read in the fluid cells beside them; `wall_heat_flux` is signed power received by each obstacle face divided by its complete tessellated area, in model power/area units (positive into the wall); histories interpolate at the shown frame without extrapolation; recorded adiabatic faces are zero, missing histories remain uncoloured; no slice is drawn for this surface-only field. `show: false` draws the part in its own colours"#,
    form: Some(super::forms::FLOW_SURFACE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::FluidResult],
    run: surface,
};

pub const STREAMLINES: CommandSpec = CommandSpec {
    id: "results.streamlines",
    label: "Streamlines",
    params: r#"{"step": "Flow", "show": true, "field"?: "velocity" | "pressure" | "temperature", "count": 64, "max_steps": 4000, "seeds": [[x, y, z], …], "line": {"from": [x, y, z], "to": [x, y, z]}, "return_points": false, "frame": 10} — streamlines of a fluid step, traced downstream through its velocity field (trilinear between the cells, midpoint rule, half-cell steps) and coloured by speed or temperature when that field is selected (plain for pressure): from `seeds` (at most 2000 points), from `count` points evenly along `line`, or else from `count` seeds (1 to 2000, default 64) on the inlet face upstream of the obstacles; each at most `max_steps` steps (1 to 100000, default 4000), 2 000 000 points in all; `show: false` hides them; `frame` as for results.slice. Replies with the view and `traced`: the streamlines, their points, the seeds and how many started none (outside the fluid); with `return_points`, `traced.lines` lists each line's `points` ([x, y, z] from the seed downstream), the `speed` at each and why it stopped (`stop`), whole lines up to 100 000 points in all (`lines_omitted` counts the rest, with a warning)"#,
    form: Some(super::forms::STREAMLINES),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::FlowResult],
    run: streamlines,
};

pub const VIEW_SAVE: CommandSpec = CommandSpec {
    id: "results.view.save",
    label: "Save Range to Step",
    params: r#"{} — saves the shown finite-volume vorticity range into its step as `vorticity_range`, a multiple of U/D (the reference's speed over its length), so the range follows unit and size changes; the shown upper bound is taken (a lower bound left must be its negative). A model edit: undo restores the step's range"#,
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[Requirement::ResultsShown],
    run: view_save,
};

pub const CLEAR: CommandSpec = CommandSpec {
    id: "results.clear",
    label: "Hide Results",
    params: "{} — back to the model: hides the deformed shape, contours and modes",
    form: Some(&[]),
    kind: CommandKind::Session,
    requires: &[Requirement::ResultsShown],
    run: clear,
};

/// Most sets one reaction sum lists.
const MAX_SETS: usize = 1000;
/// Largest deformation scale factor.
const MAX_SCALE: f64 = crate::results::MAX_DEFORMATION_SCALE;

fn solved_list(s: &Session) -> String {
    let names: Vec<&str> = s.result_steps().map(|(n, _)| n).collect();
    if names.is_empty() { "no step is solved yet (solve.static, solve.frequency)".into() } else { format!("solved steps: {}", names.join(", ")) }
}

/// The steps a command works on.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Want {
    Any,
    /// Steps with modes: frequency, buckling and cavity.
    Modes,
    /// Steps with frames: explicit dynamics, fluid, nonlinear static (one per converged
    /// increment) and harmonic (one per frequency).
    Frames,
    Fluid,
    /// Fluid steps of either solver: lattice or finite-volume.
    Flow,
    /// Driven electromagnetic steps: their S-matrix and far field.
    Driven,
    /// Steps solved on the model's mesh, for the command named, which reads a result through
    /// the mesh's nodes and elements: not a grid solve's ([`crate::StepResult::on_mesh`]).
    Mesh(&'static str),
}

impl Want {
    fn fits(self, s: &Session, step: &str) -> bool {
        s.latest_result(step).is_some_and(|(r, _)| match (self, r.kind()) {
            (Want::Mesh(_), _) => r.on_mesh("").is_ok(),
            (Want::Any, _) | (Want::Frames | Want::Fluid | Want::Flow, Kind::Fluid(_)) | (Want::Flow, Kind::FluidFv(_)) => true,
            (Want::Modes, Kind::Frequency(_) | Kind::Buckling(_) | Kind::Cavity(_)) => true,
            (Want::Frames, Kind::Explicit(_) | Kind::Harmonic(_) | Kind::FluidFv(_)) => true,
            (Want::Frames, Kind::Static(r)) => r.nonlinear.is_some(),
            (Want::Driven, Kind::Driven(_)) => true,
            (Want::Modes | Want::Frames | Want::Fluid | Want::Flow | Want::Driven, _) => false,
        })
    }
    fn name(self) -> &'static str {
        match self {
            Want::Any => "solved",
            Want::Modes => "frequency, buckling or cavity",
            Want::Frames => "explicit, fluid, nonlinear static or harmonic",
            Want::Fluid | Want::Flow => "fluid",
            Want::Driven => "driven",
            Want::Mesh(_) => "mesh-solved",
        }
    }
}

/// The step a command works on: `step`, else the step shown, else the first solved one
/// (current results first) of the kind it wants.
pub(crate) fn step_for(s: &Session, p: &Value, want: Want) -> Result<String> {
    if let Some(name) = opt::<String>(p, "step")? {
        if s.latest_result(&name).is_none() {
            return Err(EngineError::Params(format!("step `{name}` has no result; {}", solved_list(s))));
        }
        if !want.fits(s, &name) {
            if let (Want::Mesh(what), Some((r, _))) = (want, s.latest_result(&name)) {
                r.on_mesh(what)?;
            }
            return Err(EngineError::Params(format!("step `{name}` is not a {} step", want.name())));
        }
        return Ok(name);
    }
    if let Some(v) = &s.results_view
        && want.fits(s, &v.step)
    {
        return Ok(v.step.clone());
    }
    let mut steps: Vec<(&str, bool)> = s.result_steps().filter(|(n, _)| want.fits(s, n)).collect();
    // Current results first, then by name (stable).
    steps.sort_by_key(|(_, current)| !*current);
    steps.first().map(|(n, _)| n.to_string()).ok_or_else(|| {
        EngineError::Params(if want == Want::Any { solved_list(s) } else { format!("no {} step has a result; {}", want.name(), solved_list(s)) })
    })
}

/// The view of `step`: the one shown, or the step's first look ([`ResultsView::for_result`])
/// when another step (or none) is shown.
fn view_of<'a>(s: &'a mut Session, step: &str) -> Result<&'a mut ResultsView> {
    if s.results_view.as_ref().is_none_or(|v| v.step != step) {
        let fresh = s.latest_result(step).map(|(r, _)| ResultsView::for_result(r, &s.model)).ok_or_else(|| EngineError::Params(solved_list(s)))?;
        s.results_view = Some(fresh);
    }
    crate::external_view::hide(s);
    s.results_view.as_mut().ok_or_else(|| EngineError::Params("no results are shown".into()))
}

fn deformed(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let show = opt::<bool>(p, "show")?.unwrap_or(true);
    let scale = match p.get("scale") {
        None => None,
        Some(Value::String(a)) if a == "auto" => Some(None),
        Some(v) => Some(Some(
            v.as_f64()
                .filter(|x| x.is_finite() && (0.0..=MAX_SCALE).contains(x))
                .map(f64::abs)
                .ok_or_else(|| EngineError::Params(format!("`scale` must be \"auto\" or a factor from 0 (undeformed) to {MAX_SCALE}")))?,
        )),
    };
    let v = view_of(s, &step)?;
    v.deformed = show;
    if let Some(scale) = scale {
        v.scale = scale;
    }
    Ok(s.results_report())
}

fn contour(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let name = opt::<String>(p, "field")?.ok_or_else(|| EngineError::param("field", ProblemKind::Required))?;
    let field = match name.as_str() {
        "none" => None,
        id => Some(Field::parse(id).ok_or_else(|| {
            let ids: Vec<&str> = Field::ALL.iter().map(|f| f.id()).collect();
            EngineError::Params(format!("unknown field `{id}` (one of {}, or none)", ids.join(", ")))
        })?),
    };
    let bands = match p.get("bands") {
        None => None,
        Some(b) => Some(
            b.as_u64()
                .and_then(|n| u32::try_from(n).ok())
                .filter(|n| (MIN_BANDS..=MAX_BANDS).contains(n))
                .ok_or_else(|| EngineError::Params(format!("`bands` must be a whole number from {MIN_BANDS} to {MAX_BANDS}")))?,
        ),
    };
    if let (Some(f), Some((r, _))) = (field, s.latest_result(&step))
        && !crate::results::available_in(&s.model, r).contains(&f)
    {
        if f.is_fatigue() {
            // Say why: no assessment, a step that is not linear static, no fatigue data.
            let e = crate::fatigue::availability(&s.model, r)?;
            if f == Field::FatigueLogLife && e.once {
                return Err(EngineError::Params(crate::fatigue::ONCE_HAS_NO_LIFE.into()));
            }
            return Err(EngineError::Params(format!("{} is not available for step `{step}`: no material in use has an endurance limit", f.label())));
        }
        if f == Field::Temperature && matches!(r.kind(), Kind::Fluid(_)) {
            return Err(EngineError::Params(format!(
                "temperature is not available for fluid step `{step}`: its frames have no complete temperature field (isothermal flow)"
            )));
        }
        if f == Field::WallHeatFlux {
            return Err(EngineError::Params(format!("wall heat flux is not available for step `{step}`: it requires thermal obstacle histories")));
        }
        let lacks = match r.kind() {
            Kind::Fluid(_) | Kind::FluidFv(_) if f.is_stress() => format!("a flow result has no stress fields ({})", f.label()),
            Kind::Frequency(_) | Kind::Buckling(_) if f.is_stress() => format!("{} is not available (mode shapes have no stress scale)", f.label()),
            Kind::Static(r) if (f.is_stress() || f == Field::SafetyFactor) && !r.beams.is_empty() && !crate::results::has_nodal_stress(r) => {
                format!(
                    "step `{step}` has no {}: beams have section forces, not a stress at their nodes (solve.probe with `elements`)",
                    f.label().to_lowercase()
                )
            }
            _ => format!("step `{step}` has no {}", f.label().to_lowercase()),
        };
        return Err(EngineError::Params(lacks));
    }
    if let Some(f) = field.filter(|f| f.needs_current_solve())
        && let Some((r, current)) = s.latest_result(&step)
    {
        if !current {
            return Err(EngineError::Params(f.stale_message().into()));
        }
        if f == Field::SafetyFactor {
            let pick = s.results_view.as_ref().filter(|v| v.step == step).map(|v| v.pick()).unwrap_or_default();
            crate::results::field_values(&s.model, r, f, pick)?;
        }
    }
    // The legend's range is in the field's display unit; it is kept in SI.
    let range = match (p.get("range"), field, s.latest_result(&step)) {
        (None, ..) => None,
        (Some(r), Some(f), Some((result, _))) => {
            let input = s.input_units().clone();
            let stored = |v: f64| f.stored(result, v, &input);
            Some(legend_range(r, &|k, v| match f.quantity().filter(|_| !f.is_mode_shape(result)) {
                Some(q) if !v.is_number() => {
                    crate::units::read(v, q, &input).map(|x| x.map_err(|e| EngineError::invalid(format!("range/{k}"), e.to_string())))
                }
                _ => v.as_f64().filter(|x| x.is_finite()).map(|x| Ok(stored(x))),
            })?)
        }
        (Some(r), ..) => Some(legend_range(r, &|_, v| v.as_f64().filter(|x| x.is_finite()).map(Ok))?),
    };
    // Evaluated once every parameter holds and before the view changes: a cancel, or a history past the work limit,
    // leaves the contour shown.
    if let Some(f) = field.filter(|f| f.is_fatigue())
        && let Some((r, _)) = s.latest_result(&step)
    {
        s.field_values(r, f, Default::default())?;
    }
    if field == Some(Field::WallHeatFlux)
        && let Some((r, _)) = s.latest_result(&step)
        && let Kind::Fluid(f) = r.kind()
    {
        let pick = s.results_view.as_ref().filter(|v| v.step == step).map(|v| v.pick()).unwrap_or_default();
        crate::flow::wall::faces(s, f, pick)?;
    }
    let v = view_of(s, &step)?;
    if v.contour != field {
        (v.range_min, v.range_max) = (None, None);
    }
    v.contour = field;
    if let Some(b) = bands {
        v.bands = b;
    }
    if let Some((lo, hi)) = range {
        (v.range_min, v.range_max) = (lo, hi);
    }
    Ok(s.results_report())
}

/// `results.contour`'s `range`: `"auto"` or null (follow the field), or `{min?, max?}`, each a
/// value `value` reads (to SI; `None`: not a value), null or `"auto"`; `min` below `max`.
fn legend_range(r: &Value, value: &dyn Fn(&str, &Value) -> Option<Result<f64>>) -> Result<(Option<f64>, Option<f64>)> {
    let bound = |k: &str| -> Result<Option<f64>> {
        match r.get(k) {
            None | Some(Value::Null) => Ok(None),
            Some(Value::String(a)) if a == "auto" => Ok(None),
            Some(v) => value(k, v).ok_or_else(|| EngineError::Params(format!("`range.{k}` must be a number or \"auto\"")))?.map(Some),
        }
    };
    match r {
        Value::Null => Ok((None, None)),
        Value::String(a) if a == "auto" => Ok((None, None)),
        Value::Object(_) => {
            let (lo, hi) = (bound("min")?, bound("max")?);
            if let (Some(a), Some(b)) = (lo, hi)
                && a >= b
            {
                return Err(EngineError::Params(format!("`range.min` ({a}) must be below `range.max` ({b})")));
            }
            Ok((lo, hi))
        }
        _ => Err(EngineError::Params("`range` must be {\"min\"?, \"max\"?} or \"auto\"".into())),
    }
}

fn modes(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Modes)?;
    let count = s.latest_result(&step).and_then(|(r, _)| r.kind().modes()).unwrap_or(0);
    // A mode shape is a deformation; a cavity mode is a field.
    let shape = s.latest_result(&step).is_some_and(|(r, _)| r.kind().modal().is_some());
    let mode = match p.get("mode") {
        None => s.results_view.as_ref().filter(|v| v.step == step).map_or(1, |v| v.mode),
        Some(m) => m
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|n| (1..=count).contains(n))
            .ok_or_else(|| EngineError::Params(format!("`mode` must be from 1 to {count}")))?,
    };
    let v = view_of(s, &step)?;
    v.mode = mode;
    v.deformed = shape;
    Ok(s.results_report())
}

fn animate(s: &mut Session, p: &Value) -> Result<Value> {
    let on = opt::<bool>(p, "on")?.unwrap_or(true);
    if let Some(mut view) = s.external_view.clone().filter(|v| v.show)
        && let Some(series) = s.external_results()
    {
        view.animate = on;
        if on && series.frames.len().checked_sub(1) == Some(view.frame) {
            view.frame = 0;
        }
        view.validate(series).map_err(EngineError::Params)?;
        let result = json!({"view":view});
        s.external_view = Some(view);
        return Ok(result);
    }
    if !on {
        if let Some(v) = &mut s.results_view {
            v.animate = false;
        }
        return Ok(s.results_report());
    }
    let step = step_for(s, &json!({}), Want::Any)?;
    let fluid = s.latest_result(&step).is_some_and(|(r, _)| matches!(r.kind(), Kind::Fluid(_) | Kind::FluidFv(_)));
    let v = view_of(s, &step)?;
    v.animate = true;
    // A fluid step has nothing to deform; animating plays its frames (as results.frame does) in
    // order. A structural step animates its deformation (or an explicit step its frames).
    v.deformed = !fluid;
    Ok(s.results_report())
}

fn frame(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Frames)?;
    let times: Vec<f64> = match s.latest_result(&step).map(|(r, _)| r.kind()) {
        Some(Kind::Explicit(e)) => e.frames.iter().map(|f| f.time).collect(),
        Some(Kind::Static(r)) => r.nonlinear.as_ref().map(|h| h.load_factors()).unwrap_or_default(),
        Some(Kind::Fluid(f)) => f.frames.iter().map(|f| f.time).collect(),
        Some(Kind::FluidFv(f)) => f.frames.iter().map(|f| f.time).collect(),
        Some(Kind::Harmonic(h)) => h.frequencies(),
        _ => Vec::new(),
    };
    let last = times.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{step}` has no field frames")))?;
    // A time (explicit, fluid) is in the display system; a nonlinear static step's is a load factor.
    let time_value = match (p.get("time"), s.latest_result(&step).map(|(r, _)| r.kind())) {
        (None, _) | (Some(Value::Null), _) => None,
        (Some(v), Some(Kind::Static(_))) => Some(v.as_f64().ok_or_else(|| EngineError::param("time", ProblemKind::NotANumber))?),
        (Some(_), Some(Kind::Harmonic(_))) => {
            return Err(EngineError::invalid("time", "a harmonic step's frames are its frequencies: pick one by `frame` (from 0)"));
        }
        (Some(v), _) => Some(
            crate::units::read(v, crate::results::Quantity::Time, s.input_units())
                .ok_or_else(|| EngineError::param("time", ProblemKind::NotANumber))?
                .map_err(|e| EngineError::invalid("time", e.to_string()))?,
        ),
    };
    let k = match (p.get("frame"), time_value) {
        (Some(f), _) => f
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|n| *n <= last)
            .ok_or_else(|| EngineError::Params(format!("`frame` must be from 0 to {last}")))?,
        (None, Some(t)) if t.is_finite() => {
            times.iter().enumerate().min_by(|a, b| (a.1 - t).abs().total_cmp(&(b.1 - t).abs())).map_or(last, |(i, _)| i)
        }
        (None, Some(_)) => return Err(EngineError::param("time", ProblemKind::NotANumber)),
        (None, None) => last,
    };
    let v = view_of(s, &step)?;
    v.frame = Some(k);
    Ok(s.results_report())
}

/// The fluid step a fluid display command works on (`step`, or the one shown) and its result.
fn fluid_step(s: &Session, p: &Value) -> Result<(String, std::sync::Arc<crate::StepResult>)> {
    let step = step_for(s, p, Want::Fluid)?;
    let r = s.latest_result(&step).map(|(r, _)| r.clone()).ok_or_else(|| EngineError::Params(solved_list(s)))?;
    Ok((step, r))
}

/// A whole number in `range`, when given.
fn whole(p: &Value, key: &str, range: std::ops::RangeInclusive<u64>) -> Result<Option<u64>> {
    match p.get(key).filter(|v| !v.is_null()) {
        None => Ok(None),
        Some(v) => v.as_u64().filter(|n| range.contains(n)).map(Some).ok_or_else(|| EngineError::param(key, super::mesh::whole_in(&range))),
    }
}

/// A fluid command's `frame`: from 0 to the last; `None` when left out.
pub(super) fn fluid_frame(f: &fieldcraft_lbm::FluidResult, p: &Value) -> Result<Option<usize>> {
    let last = f.frames.len().saturating_sub(1) as u64;
    Ok(whole(p, "frame", 0..=last)?.and_then(|k| usize::try_from(k).ok()))
}

/// A whole number from 1 to `max`, when given.
fn count_param(p: &Value, key: &str, max: u32) -> Result<Option<u32>> {
    Ok(whole(p, key, 1..=u64::from(max))?.and_then(|n| u32::try_from(n).ok()))
}

/// Largest coordinate a seed may have.
const MAX_COORDINATE: f64 = 1e12; // unit-factors: a cap on hostile input

/// A point `[x, y, z]` of finite coordinates no larger than [`MAX_COORDINATE`].
fn seed_point(v: &Value) -> Option<[f64; 3]> {
    let a = v.as_array().filter(|a| a.len() == 3)?;
    let c: Vec<f64> = a.iter().filter_map(Value::as_f64).filter(|x| x.is_finite() && x.abs() <= MAX_COORDINATE).collect();
    match c[..] {
        [x, y, z] => Some([x, y, z]),
        _ => None,
    }
}

/// A slice command's `axis`: `Some(None)` hides the slice.
fn slice_axis(p: &Value) -> Result<Option<Option<Axis>>> {
    Ok(match opt::<String>(p, "axis")?.as_deref() {
        None => None,
        Some("none") => Some(None),
        Some(a) => Some(Some(Axis::parse(a).ok_or_else(|| EngineError::invalid("axis", "must be x, y, z or none"))?)),
    })
}

/// A slice command's `position`: `Some(None)` is "auto".
fn slice_at(p: &Value) -> Result<Option<Option<f64>>> {
    Ok(match p.get("position").filter(|v| !v.is_null()) {
        None => None,
        Some(Value::String(a)) if a == "auto" => Some(None),
        Some(v) => Some(Some(v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| EngineError::param("position", ProblemKind::NotANumber))?)),
    })
}

/// [`slice`] for a finite-volume step: a plane through its cells, normal to an axis or of any direction.
fn fv_slice(s: &mut Session, p: &Value, step: &str, r: &crate::StepResult, f: &fieldcraft_fv::result::FvResult) -> Result<Value> {
    let field = fluid_field(p, r)?;
    let (axis, position) = (slice_axis(p)?, slice_at(p)?);
    let triple = |key: &str| match p.get(key).filter(|v| !v.is_null()) {
        None => Ok(None),
        Some(v) => seed_point(v).map(Some).ok_or_else(|| EngineError::invalid(key, "must be [x, y, z], finite numbers")),
    };
    let (origin, normal) = (triple("origin")?, triple("normal")?);
    if (origin.is_some() || normal.is_some()) && (axis.is_some() || position.is_some()) {
        return Err(EngineError::Params("a slice is normal to `axis` at `position`, or to `normal` through `origin`: give one or the other".into()));
    }
    let last = f.frames.len().saturating_sub(1) as u64;
    let frame = whole(p, "frame", 0..=last)?.and_then(|k| usize::try_from(k).ok());
    let bounds = crate::fv::flow::bounds(&s.model, f);
    if bounds.is_empty() {
        return Err(EngineError::Params(format!("the cells of step `{step}` are no longer in the model; solve it again")));
    }
    let flow = s.results_view.as_ref().filter(|v| v.step == step).and_then(|v| v.flow.clone());
    let flow = flow.unwrap_or(FlowView { slice: None, surface: false, streamlines: None });
    let shown = flow.slice.clone();
    let slice = if origin.is_some() || normal.is_some() {
        let kept = shown.as_ref().and_then(|s| s.oblique);
        let normal = normal
            .or(kept.map(|o| o.normal))
            .ok_or_else(|| EngineError::invalid("normal", "is required: the slice shown is normal to an axis, moved by `position`"))?;
        let middle = bounds.center();
        let origin = origin.or(kept.map(|o| o.origin)).unwrap_or([middle.x, middle.y, middle.z]);
        let plane = fieldcraft_render::section::Plane::new(origin.into(), normal.into())
            .ok_or_else(|| EngineError::invalid("normal", "must have a direction: not all zero"))?;
        let (lo, hi) = bounds.corners().iter().map(|c| plane.distance(*c)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), d| (a.min(d), b.max(d)));
        if !(lo <= 0.0 && hi >= 0.0) {
            return Err(EngineError::invalid("origin", "the plane passes beside the cells: give a point nearer them"));
        }
        let n = plane.normal;
        let axis = shown.map_or(Axis::Y, |s| s.axis);
        Some(SliceView { axis, position: None, oblique: Some(Oblique { origin, normal: [n.x, n.y, n.z] }) })
    } else if axis == Some(None) {
        None
    } else {
        let first = || f.frames.last().map_or(Axis::Y, crate::fv::flow::across);
        // A slice of any direction has no position along an axis to keep.
        let straight = shown.as_ref().filter(|s| s.oblique.is_none());
        match (axis.flatten(), &shown) {
            // Only another field or frame: the slice stays as shown.
            (None, Some(s)) if position.is_none() => Some(s.clone()),
            (axis, _) => {
                let axis = axis.or(straight.map(|s| s.axis)).unwrap_or_else(first);
                let kept = straight.filter(|s| s.axis == axis).and_then(|s| s.position);
                Some(SliceView::normal_to(axis, position.unwrap_or(kept)))
            }
        }
    };
    if let Some(sv) = slice.as_ref().filter(|s| s.oblique.is_none())
        && let Some(at) = sv.position
    {
        let (lo, hi) = sv.axis.span(&bounds);
        if !(at >= lo && at <= hi) {
            return Err(EngineError::invalid("position", format!("must be inside the cells' box: {lo} to {hi} along {}", sv.axis.id())));
        }
    }
    // The box can hold more than the cells do: a slice of none of them would take their faces away and show nothing.
    if let Some(sv) = &slice
        && let Some(plane) = sv.plane(&bounds)
        && !crate::fv::flow::cut(&s.model, f, plane, &std::collections::BTreeSet::new()).shows()
    {
        let key = if sv.oblique.is_some() { "origin" } else { "position" };
        return Err(EngineError::invalid(key, "the plane passes beside the cells: it cuts none of them"));
    }
    let v = view_of(s, step)?;
    // A slice is drawn by a field: with contours off, the speed.
    let uncoloured = slice.is_some() && v.contour.is_none();
    set_fluid_field(v, field.or(uncoloured.then_some(Field::Velocity)));
    if frame.is_some() {
        v.frame = frame;
    }
    v.flow = Some(FlowView { slice, ..flow });
    Ok(s.results_report())
}

fn slice(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Flow)?;
    let r = s.latest_result(&step).map(|(r, _)| r.clone()).ok_or_else(|| EngineError::Params(solved_list(s)))?;
    if let Kind::FluidFv(f) = r.kind() {
        return fv_slice(s, p, &step, &r, f);
    }
    let Kind::Fluid(f) = r.kind() else { return Err(EngineError::Params(format!("step `{step}` is not a fluid step"))) };
    if let Some(key) = ["origin", "normal"].into_iter().find(|k| p.get(k).is_some_and(|v| !v.is_null())) {
        return Err(EngineError::invalid(key, "is for finite-volume steps: a lattice step's slice is normal to `axis`"));
    }
    let field = fluid_field(p, &r)?;
    let axis = slice_axis(p)?;
    // `Some(None)`: the symmetry plane along the axis, else the domain's middle.
    let position = slice_at(p)?;
    let frame = fluid_frame(f, p)?;
    let symmetry = crate::flow::symmetry_faces(&s.model, f);
    let first = FlowView::for_result(f, symmetry);
    let shown = s.results_view.as_ref().filter(|v| v.step == step).and_then(|v| v.flow.clone()).unwrap_or_else(|| first.clone());
    // Not given: the shown position; "auto": the symmetry plane along the axis, else the middle.
    let at = |axis: Axis, kept: Option<f64>| match position {
        None => kept,
        Some(None) => symmetry_position(f, axis, symmetry),
        Some(Some(x)) => Some(x),
    };
    let slice = match axis {
        Some(None) => None,
        Some(Some(a)) => {
            // A new axis starts on its symmetry plane; the same one keeps its position.
            let kept = shown.slice.as_ref().filter(|s| s.axis == a).map(|s| s.position);
            Some(SliceView::normal_to(a, at(a, kept.unwrap_or_else(|| symmetry_position(f, a, symmetry)))))
        }
        None => {
            let current = shown.slice.clone().or(first.slice);
            current.map(|s| SliceView { position: at(s.axis, s.position), ..s })
        }
    };
    if let Some(sv) = &slice
        && let Some(at) = sv.position
    {
        let g = crate::flow::grid(f);
        let (lo, hi) = (g.start(sv.axis.index()), g.end(sv.axis.index()));
        if !(at >= lo && at <= hi) {
            return Err(EngineError::invalid("position", format!("must be inside the domain: {lo} to {hi} along {}", sv.axis.id())));
        }
    }
    let v = view_of(s, &step)?;
    if let Some(field) = field {
        if v.contour != Some(field) {
            (v.range_min, v.range_max) = (None, None);
        }
        v.contour = Some(field);
    }
    if frame.is_some() {
        v.frame = frame;
    }
    v.flow = Some(FlowView { slice, ..shown });
    Ok(s.results_report())
}

fn surface(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r) = fluid_step(s, p)?;
    let Kind::Fluid(f) = r.kind() else { return Err(EngineError::Params(format!("step `{step}` is not a fluid step"))) };
    let show = opt::<bool>(p, "show")?.unwrap_or(true);
    let field = if opt::<String>(p, "field")?.as_deref() == Some("wall_heat_flux") {
        if !Field::available(&r).any(|f| f == Field::WallHeatFlux) {
            return Err(EngineError::invalid("field", "wall heat flux is unavailable: this step has no thermal obstacle histories"));
        }
        Some(Field::WallHeatFlux)
    } else {
        fluid_field(p, &r)?
    };
    let frame = fluid_frame(f, p)?;
    if field == Some(Field::WallHeatFlux) {
        let mut pick = s.results_view.as_ref().filter(|v| v.step == step).map(|v| v.pick()).unwrap_or_default();
        if frame.is_some() {
            pick.frame = frame;
        }
        crate::flow::wall::faces(s, f, pick)?;
    }
    let v = view_of(s, &step)?;
    set_fluid_field(v, field);
    if frame.is_some() {
        v.frame = frame;
    }
    let mut flow = FlowView::of(v, f).into_owned();
    flow.surface = show;
    v.flow = Some(flow);
    Ok(s.results_report())
}

fn streamlines(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Frames)?;
    let r = s.latest_result(&step).map(|(r, _)| r.clone()).ok_or_else(|| EngineError::Params(solved_list(s)))?;
    if let Kind::FluidFv(f) = r.kind() {
        return fv_streamlines(s, p, &step, &r, f);
    }
    let Kind::Fluid(f) = r.kind() else { return Err(EngineError::Params(format!("step `{step}` is not a fluid step"))) };
    let field = fluid_field(p, &r)?;
    let args = streamline_args(p)?;
    let list = opt::<bool>(p, "return_points")?.unwrap_or(false);
    let frame = fluid_frame(f, p)?;
    let v = view_of(s, &step)?;
    set_fluid_field(v, field);
    let mut flow = FlowView::of(v, f).into_owned();
    flow.streamlines = streamline_settings(flow.streamlines.take(), args);
    if frame.is_some() {
        v.frame = frame;
    }
    let pick = v.pick();
    let traced = flow.streamlines.clone();
    v.flow = Some(flow);
    let mut out = s.results_report();
    if let Some(sl) = traced {
        // Traced once: the plot drawn after this reply takes the same lines from the session.
        let k = crate::flow::frame_index(f, pick)?;
        let (seeds, lines) = s.traced.trace(&r, k, &sl)?;
        out["traced"] = traced_report(&lines, seeds, sl.max_steps, list);
    }
    Ok(out)
}

/// [`streamlines`] for a finite-volume step: the same arguments, traced through its cells on the model.
fn fv_streamlines(
    s: &mut Session,
    p: &Value,
    step: &str,
    r: &std::sync::Arc<crate::StepResult>,
    f: &fieldcraft_fv::result::FvResult,
) -> Result<Value> {
    let args = streamline_args(p)?;
    let list = opt::<bool>(p, "return_points")?.unwrap_or(false);
    let last = f.frames.len().saturating_sub(1) as u64;
    let frame = whole(p, "frame", 0..=last)?.and_then(|k| usize::try_from(k).ok());
    let v = view_of(s, step)?;
    let mut flow = v.flow.clone().unwrap_or(FlowView { slice: None, surface: false, streamlines: None });
    flow.streamlines = streamline_settings(flow.streamlines.take(), args);
    if frame.is_some() {
        v.frame = frame;
    }
    let pick = v.pick();
    let traced = flow.streamlines.clone();
    v.flow = Some(flow);
    let mut out = s.results_report();
    if let Some(sl) = traced {
        let (k, _) = crate::fv::fields::pick_frame(f, pick)?;
        let (seeds, lines) = s.traced.trace_fv(&s.model, r, k, &sl)?;
        out["traced"] = traced_report(&lines, seeds, sl.max_steps, list);
    }
    Ok(out)
}

/// The arguments of a streamlines command, checked.
struct StreamlineArgs {
    show: bool,
    count: Option<u32>,
    max_steps: Option<u32>,
    seeds: Option<Vec<[f64; 3]>>,
    line: Option<([f64; 3], [f64; 3])>,
}

fn streamline_args(p: &Value) -> Result<StreamlineArgs> {
    let show = opt::<bool>(p, "show")?.unwrap_or(true);
    let count = count_param(p, "count", MAX_STREAMLINES)?;
    let max_steps = count_param(p, "max_steps", MAX_STREAMLINE_STEPS)?;
    let max = MAX_STREAMLINES as usize;
    let seeds = match p.get("seeds").filter(|v| !v.is_null()) {
        None => None,
        Some(_) => {
            let list = super::points(p, "seeds", max)?;
            if list.is_empty() || list.iter().flatten().any(|c| !(c.is_finite() && c.abs() <= MAX_COORDINATE)) {
                return Err(EngineError::invalid("seeds", format!("must be 1 to {max} points [x, y, z] of finite coordinates")));
            }
            Some(list)
        }
    };
    let line = match p.get("line").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => {
            let end = |k: &str| v.get(k).and_then(seed_point);
            match (end("from"), end("to")) {
                (Some(a), Some(b)) => Some((a, b)),
                _ => return Err(EngineError::invalid("line", "must be {\"from\": [x, y, z], \"to\": [x, y, z]} of finite coordinates")),
            }
        }
    };
    if seeds.is_some() && line.is_some() {
        return Err(EngineError::invalid("line", "give `seeds` or `line`, not both"));
    }
    Ok(StreamlineArgs { show, count, max_steps, seeds, line })
}

/// The streamline settings a command sets: `current` with the arguments applied, or none when they hide them.
fn streamline_settings(current: Option<StreamlineView>, a: StreamlineArgs) -> Option<StreamlineView> {
    if !a.show {
        return None;
    }
    let mut sl = current.unwrap_or_default();
    sl.count = a.count.unwrap_or(sl.count);
    sl.max_steps = a.max_steps.unwrap_or(sl.max_steps);
    sl.seeds = match (a.seeds, a.line) {
        (Some(points), _) => Some(points),
        (None, Some((from, to))) => {
            let n = sl.count.max(1);
            let at = |i: u32| if n == 1 { 0.5 } else { f64::from(i) / f64::from(n - 1) };
            Some((0..n).map(|i| std::array::from_fn(|k| from[k] + (to[k] - from[k]) * at(i))).collect())
        }
        (None, None) => None,
    };
    Some(sl)
}

/// The `traced` part of a streamlines reply: the lines, their points, the seeds and how many started none.
fn traced_report(lines: &[fieldcraft_render::flow::Streamline], seeds: usize, max_steps: u32, list: bool) -> Value {
    use fieldcraft_render::flow::{MAX_STREAMLINE_POINTS, StopReason};
    let points: usize = lines.iter().map(|l| l.points.len()).sum();
    let count = |why: StopReason| lines.iter().filter(|l| l.stop == why).count();
    let (step_cap, budget) = (count(StopReason::StepCap), count(StopReason::Budget));
    let mut warnings = Vec::new();
    if step_cap > 0 {
        warnings.push(format!("{step_cap} of {} lines reached the step cap of {max_steps} steps and were cut short", lines.len()));
    }
    if budget > 0 {
        warnings.push(format!("{budget} of {} lines were cut short by the point budget of {MAX_STREAMLINE_POINTS} points", lines.len()));
    }
    let listed = if list { listed_lines(lines) } else { Vec::new() };
    let omitted = if list { lines.len() - listed.len() } else { 0 };
    if omitted > 0 {
        warnings.push(format!(
            "{omitted} of {} lines are not listed: a reply lists at most {MAX_LISTED_POINTS} points (lower `count` or `max_steps`)",
            lines.len()
        ));
    }
    let mut out = json!({"streamlines": lines.len(), "points": points, "seeds": seeds, "no_start": seeds.saturating_sub(lines.len()),
        "stopped": {"boundary": count(StopReason::Boundary), "solid": count(StopReason::Solid), "stagnant": count(StopReason::Stagnant),
            "step_cap": step_cap, "budget": budget, "lost": count(StopReason::Lost)},
        "warnings": warnings});
    if list {
        out["lines"] = Value::Array(listed);
        out["lines_omitted"] = json!(omitted);
    }
    out
}

/// Most points a `results.streamlines` reply lists.
const MAX_LISTED_POINTS: usize = 100_000;

/// The first lines whole, up to [`MAX_LISTED_POINTS`] points: their points, speeds and why each stopped.
fn listed_lines(lines: &[fieldcraft_render::flow::Streamline]) -> Vec<Value> {
    use fieldcraft_render::flow::StopReason;
    let mut points = 0usize;
    lines
        .iter()
        .take_while(|l| {
            points = points.saturating_add(l.points.len());
            points <= MAX_LISTED_POINTS
        })
        .map(|l| {
            let stop = match l.stop {
                StopReason::Boundary => "boundary",
                StopReason::Solid => "solid",
                StopReason::Stagnant => "stagnant",
                StopReason::StepCap => "step_cap",
                StopReason::Budget => "budget",
                StopReason::Lost => "lost",
            };
            let xyz: Vec<[f64; 3]> = l.points.iter().map(|p| [p.x, p.y, p.z]).collect();
            json!({"points": xyz, "speed": l.speed, "stop": stop})
        })
        .collect()
}

fn fluid_field(p: &Value, r: &crate::StepResult) -> Result<Option<Field>> {
    let field = match opt::<String>(p, "field")?.as_deref() {
        None => return Ok(None),
        Some("velocity") => Field::Velocity,
        Some("pressure") => Field::Pressure,
        Some("temperature") => Field::Temperature,
        Some("vorticity") => Field::Vorticity,
        Some(_) => return Err(EngineError::invalid("field", "must be velocity, pressure, temperature or vorticity")),
    };
    if !Field::available(r).any(|f| f == field) {
        let why = if field == Field::Vorticity {
            "vorticity is unavailable: only a finite-volume step keeps it"
        } else {
            "temperature is unavailable: this isothermal step has no complete temperature field in its frames"
        };
        return Err(EngineError::invalid("field", why));
    }
    Ok(Some(field))
}

fn set_fluid_field(view: &mut ResultsView, field: Option<Field>) {
    if let Some(field) = field {
        if view.contour != Some(field) {
            (view.range_min, view.range_max) = (None, None);
        }
        view.contour = Some(field);
    }
}

/// Saves the shown vorticity range of a finite-volume step into its model step, as the multiple of U/D its bound is.
fn view_save(s: &mut Session, _: &Value) -> Result<Value> {
    let view = s.results_view.clone().ok_or_else(|| EngineError::Params("no result is shown".into()))?;
    let multiple = {
        let Some((r, _)) = s.latest_result(&view.step) else { return Err(EngineError::Params(format!("step `{}` has no result", view.step))) };
        let crate::StepResult::FluidFv(f) = r.as_ref() else {
            return Err(EngineError::Params("the shown result is not a finite-volume step".into()));
        };
        if view.contour != Some(Field::Vorticity) {
            return Err(EngineError::Params("the shown contour is not the vorticity".into()));
        }
        let reference =
            f.reference.as_ref().ok_or_else(|| EngineError::Params("the step has no reference speed and length to scale a range by".into()))?;
        let Some(bound) = view.range_max else {
            return Err(EngineError::Params("the shown range follows the field: set a range with results.contour first".into()));
        };
        if view.range_min.is_some_and(|lo| lo != -bound) {
            return Err(EngineError::Params("the shown vorticity range is not symmetric about zero".into()));
        }
        (bound / reference.rate(), bound)
    };
    let (multiple, bound) = multiple;
    let mut step = s.model.step(&view.step).cloned().ok_or_else(|| EngineError::Params(format!("no step `{}`", view.step)))?;
    let fieldcraft_model::Procedure::FluidFv(mut flow) = step.procedure.clone() else {
        return Err(EngineError::Params(format!("step `{}` is not a finite-volume step", view.step)));
    };
    flow.vorticity_range = Some(multiple);
    step.set_procedure(fieldcraft_model::Procedure::FluidFv(flow));
    s.model.replace_step(step)?;
    Ok(json!({"step": view.step, "vorticity_range": multiple, "bound": bound}))
}

fn clear(s: &mut Session, _: &Value) -> Result<Value> {
    crate::external_view::hide(s);
    s.results_view = None;
    Ok(json!({"view": null}))
}

fn reactions(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let about = if p.get("about").is_some() { xyz(p, "about")? } else { [0.0; 3] };
    if !about.iter().all(|c| c.is_finite()) {
        return Err(EngineError::param("about", ProblemKind::NotAVector { len: 3 }));
    }
    let frame_index: Option<usize> = opt(p, "frame")?;
    let Some((result, current)) = s.latest_result(&step) else { return Err(EngineError::Params(solved_list(s))) };
    if let Some(grid) = result.grid() {
        if frame_index.is_some() {
            return Err(EngineError::invalid("frame", "is for nonlinear static steps"));
        }
        if p.get("about").is_some() {
            return Err(EngineError::invalid("about", "is for results solved on a mesh: a grid solve keeps no moment"));
        }
        let sets = reaction_sets(s, &step, p)?;
        return grid_reactions(s, &step, grid, &sets, current);
    }
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::Params(format!(
            "step `{step}` is not a static step: reactions are kept for static steps (explicit steps keep the constraint force history, solve.history)"
        )));
    };
    let frame = match frame_index {
        None => None,
        Some(k) => Some(nonlinear_frame(&step, r, k)?),
    };
    let sets = reaction_sets(s, &step, p)?;
    // Nonlinear steps take no shells or beams, so their frames have no moments at nodes.
    let reaction = |i: usize| -> Option<([f64; 3], [f64; 3])> {
        match frame {
            Some(f) => Some((f.reaction_at(i), [0.0; 3])),
            None => Some((r.reaction.get(i).copied()?, r.reaction_moment.get(i).copied().unwrap_or_default())),
        }
    };
    let lever = Lever::new(&s.model, &step, about);
    let displacement = frame.map_or(&r.displacement, |f| &f.displacement);
    let mut per_set = Vec::with_capacity(sets.len());
    for name in &sets {
        let resolved = s.model.resolve_set(name)?;
        let mut row = reaction_sum(s, r, &reaction, displacement, &mut resolved.nodes.iter().copied(), lever);
        row["set"] = json!(name);
        per_set.push(row);
    }
    // The supports held at a reference point: its reaction is its own, not its nodes'.
    let mut points = Vec::with_capacity(r.reference_points.len());
    for (k, p) in r.reference_points.iter().enumerate() {
        let state = match frame {
            Some(f) => f.reference_points.get(k).map(|p| (p.reaction, p.displacement)),
            None => Some((p.reaction, p.displacement)),
        };
        let Some((own @ [fx, fy, fz, mx, my, mz], [ux, uy, uz, ..])) = state else { continue };
        let Some(point) = s.model.reference_point(&p.name) else {
            if own.iter().all(|v| *v == 0.0) {
                continue;
            }
            return Err(EngineError::Params(format!(
                "step `{step}` was solved with a reaction at the reference point `{}`, which the model no longer has: solve the step again",
                p.name
            )));
        };
        points.push((p.name.as_str(), [fx, fy, fz], lever.moment([fx, fy, fz], [mx, my, mz], point.xyz, [ux, uy, uz])));
    }
    let mut total = reaction_sum(s, r, &reaction, displacement, &mut r.nodes.iter().copied(), lever);
    for (_, force, moment) in &points {
        for (key, own) in [("force", force), ("moment", moment)] {
            for (sum, v) in total[key].as_array_mut().into_iter().flatten().zip(own) {
                *sum = json!(sum.as_f64().unwrap_or(0.0) + v);
            }
        }
    }
    // Springs and elastic connectors to the ground hold the model as supports do: their force is
    // no node's reaction, and the total is short of it.
    let ground = ground_rows(&s.model, r, frame, lever)?;
    // They come from the stiffnesses as they are now: after an edit they need not be the forces of
    // the solve, and a wrong force is worse than none.
    if let Some(row) = ground.first().filter(|_| !current) {
        return Err(EngineError::Params(format!(
            "the model changed since step `{step}` was solved, and the force of its {} `{}` to the ground follows from its stiffness now: solve the step again",
            row["kind"].as_str().unwrap_or("spring"),
            row["name"].as_str().unwrap_or_default()
        )));
    }
    for row in &ground {
        for key in ["force", "moment"] {
            for (sum, v) in total[key].as_array_mut().into_iter().flatten().zip(row[key].as_array().into_iter().flatten()) {
                *sum = json!(sum.as_f64().unwrap_or(0.0) + v.as_f64().unwrap_or(0.0));
            }
        }
    }
    let held = |name: &str| {
        let at = |bc: &String| matches!(s.model.boundary_condition(bc).map(|b| b.target()), Some(fieldcraft_model::Target::ReferencePoint(n)) if n == name);
        s.model.step(&step).is_some_and(|st| st.boundary_conditions.iter().any(at))
    };
    // One with a reaction and no support of its own is listed too: the total includes it.
    let carried = |force: &[f64; 3], moment: &[f64; 3]| force.iter().chain(moment).any(|v| *v != 0.0);
    let rows: Vec<Value> = points
        .iter()
        .filter(|(name, force, moment)| held(name) || carried(force, moment))
        .map(|(name, force, moment)| json!({"name": name, "force": force, "moment": moment}))
        .collect();
    let mut out = json!({"step": step, "stale": !current, "about": about, "sets": per_set, "total": total});
    if lever.revolved {
        out["axisymmetric"] = json!(true);
        out["note"] = json!(
            "a body of revolution: forces are summed round the whole circumference, so X is the radial force of the ring, not a net force, and does not balance the radial load (hoop stress carries the rest); the only moment is the torque about Y"
        );
    }
    if !rows.is_empty() {
        out["reference_points"] = json!(rows);
    }
    if !ground.is_empty() {
        out["ground"] = json!(ground);
    }
    match (frame_index, frame) {
        (Some(k), Some(f)) => {
            out["frame"] = json!(k);
            out["load_factor"] = json!(f.load_factor);
        }
        _ => out["applied"] = json!(r.applied_total),
    }
    Ok(out)
}

/// [`reactions`] of a grid solve, which keeps the force of every supported face and no
/// moment: the force summed over the faces of each set, and over every supported face.
fn grid_reactions(s: &Session, step: &str, grid: &crate::results::GridResult, sets: &[String], current: bool) -> Result<Value> {
    let mut per_set = Vec::with_capacity(sets.len());
    for name in sets {
        let set = s.model.set(name).ok_or_else(|| EngineError::Params(format!("no set `{name}`")))?;
        let mesh = !(set.nodes.is_empty() && set.elements.is_empty() && set.faces.is_empty() && set.edges.is_empty());
        let other = set.geometry.iter().any(|g| !grid.bodies.contains(&g.body) || g.entity.dimension() < 2);
        if mesh || other {
            return Err(EngineError::Params(format!(
                "step `{step}` was solved on a grid, which keeps the reactions of faces of {}: set `{name}` has {}",
                grid.named(),
                if mesh { "nodes or elements of a mesh" } else { "edges, vertices or another body" }
            )));
        }
        // A body has every face of its own.
        let named = |r: &&crate::results::FaceReaction| {
            fieldcraft_model::GeometryRef::face(r.body.as_str(), r.face.as_str())
                .is_ok_and(|face| set.geometry.iter().any(|g| (g.entity == fieldcraft_model::Entity::Body && g.body == r.body) || g.selects(&face)))
        };
        let mut row = face_sum(grid.reactions.iter().filter(named));
        row["set"] = json!(name);
        per_set.push(row);
    }
    let total = face_sum(grid.reactions.iter());
    Ok(json!({
        "step": step,
        "stale": !current,
        "sets": per_set,
        "total": total,
        "applied": grid.result.applied_total,
        "note": "solved on a grid: the force of each supported face is kept, not where on the face it acts, so no moment is summed",
    }))
}

/// The force of the faces `picked` in all, how many they are, and no moment.
fn face_sum<'a>(picked: impl Iterator<Item = &'a crate::results::FaceReaction>) -> Value {
    let (mut force, mut faces) = ([0.0; 3], 0usize);
    for reaction in picked {
        for (total, f) in force.iter_mut().zip(reaction.force) {
            *total += f;
        }
        faces += 1;
    }
    json!({"faces": faces, "force": force, "moment": Value::Null})
}

/// Frame `k` of a nonlinear static step.
pub(crate) fn nonlinear_frame<'a>(step: &str, r: &'a fieldcraft_solver::StaticResult, k: usize) -> Result<&'a fieldcraft_solver::nonlinear::Frame> {
    let h = r
        .nonlinear
        .as_ref()
        .ok_or_else(|| EngineError::invalid("frame", format!("step `{step}` is a linear static step: it has one state and no frames")))?;
    h.frames.get(k).ok_or_else(|| {
        EngineError::invalid("frame", format!("step `{step}` has frames 0 to {}; there is no frame {k}", h.frames.len().saturating_sub(1)))
    })
}

/// The sets `p.sets` names (at most [`MAX_SETS`]); none or an empty list (a form with none
/// ticked): the sets the step's boundary conditions hold.
pub(crate) fn reaction_sets(s: &Session, step: &str, p: &Value) -> Result<Vec<String>> {
    Ok(match p.get("sets").filter(|v| v.as_array().is_none_or(|a| !a.is_empty())) {
        Some(v) => {
            let list = v
                .as_array()
                .filter(|a| a.len() <= MAX_SETS)
                .ok_or_else(|| EngineError::Params(format!("`sets` must be a list of at most {MAX_SETS} set names")))?;
            list.iter()
                .map(|n| n.as_str().map(str::to_string).ok_or_else(|| EngineError::param("sets", ProblemKind::NotNames)))
                .collect::<Result<_>>()?
        }
        None => {
            let mut names: Vec<String> = s
                .model
                .step(step)
                .map(|st| st.boundary_conditions.iter().filter_map(|bc| s.model.boundary_condition(bc)?.target().set().map(str::to_string)).collect())
                .unwrap_or_default();
            names.sort();
            names.dedup();
            names
        }
    })
}

/// The force and the moment about `about` that each spring and each elastic connector to the
/// ground exerts on the model, by name: −k (c · u) c for a stiffness k along the direction c of a
/// node's six motions u, summed over the nodes it holds. Read from the model as it is now, as
/// the nodes' places are.
pub(crate) fn ground_rows(
    model: &fieldcraft_model::Model,
    r: &fieldcraft_solver::StaticResult,
    frame: Option<&fieldcraft_solver::nonlinear::Frame>,
    lever: Lever,
) -> Result<Vec<Value>> {
    if model.springs().is_empty() && model.connectors().is_empty() {
        return Ok(Vec::new());
    }
    let resolved = model.resolve()?;
    // (kind, name, node, direction, stiffness) of each spring to the ground.
    let mut held: Vec<(&str, &str, u32, [f64; 6], f64)> = Vec::new();
    for k in resolved.springs.iter().filter(|k| k.second.is_none() && !k.dashpot) {
        held.push(("spring", &k.name, k.first, k.direction.coefficients(), k.value));
    }
    for c in resolved.connectors.iter().filter(|c| c.second.is_none()) {
        for (component, k) in c.stiffness.iter().enumerate().filter(|(_, k)| **k != 0.0) {
            let Some(axis) = c.frame.get(component % 3) else { continue };
            let mut along = [0.0; 6];
            for (slot, a) in along.iter_mut().skip(component / 3 * 3).zip(axis) {
                *slot = *a;
            }
            held.push(("connector", &c.name, c.first, along, *k));
        }
    }
    // The motion of a node or a reference point as shown, and where it is.
    let motion = |label: u32| -> Option<([f64; 6], [f64; 3])> {
        if let Some(k) = r.reference_points.iter().position(|p| p.label == label) {
            let point = r.reference_points.get(k)?;
            let u = match frame {
                Some(f) => f.reference_points.get(k)?.displacement,
                None => point.displacement,
            };
            return Some((u, model.reference_point(&point.name)?.xyz));
        }
        let i = r.nodes.binary_search(&label).ok()?;
        let [x, y, z] = *frame.map_or(&r.displacement, |f| &f.displacement).get(i)?;
        // Nonlinear steps turn no node, so their frames keep no rotations.
        let [a, b, c] = if frame.is_some() { [0.0; 3] } else { r.rotation.get(i).copied().unwrap_or_default() };
        Some(([x, y, z, a, b, c], model.node(label)?.xyz))
    };
    let mut sums: Vec<(&str, &str, [f64; 3], [f64; 3])> = Vec::new();
    for (kind, name, node, along, k) in held {
        let Some((u, xyz)) = motion(node) else { continue };
        let stretch: f64 = along.iter().zip(u).map(|(c, u)| c * u).sum();
        let [fx, fy, fz, mx, my, mz] = along.map(|c| -k * stretch * c);
        let (force, moment) = ([fx, fy, fz], lever.moment([fx, fy, fz], [mx, my, mz], xyz, [u[0], u[1], u[2]]));
        if sums.last().is_none_or(|(a, b, ..)| (*a, *b) != (kind, name)) {
            sums.push((kind, name, [0.0; 3], [0.0; 3]));
        }
        if let Some((_, _, f, m)) = sums.last_mut() {
            f.iter_mut().zip(force).for_each(|(sum, v)| *sum += v);
            m.iter_mut().zip(moment).for_each(|(sum, v)| *sum += v);
        }
    }
    Ok(sums.into_iter().map(|(kind, name, force, moment)| json!({"name": name, "kind": kind, "force": force, "moment": moment})).collect())
}

/// How the moments of a step's reactions are taken.
#[derive(Clone, Copy)]
pub(crate) struct Lever {
    about: [f64; 3],
    /// The forces of a step with nonlinear geometry are in equilibrium on the deformed model.
    deformed: bool,
    /// A body of revolution: a node is a ring.
    revolved: bool,
}

impl Lever {
    pub(crate) fn new(model: &fieldcraft_model::Model, step: &str, about: [f64; 3]) -> Lever {
        use fieldcraft_model::{Procedure, SectionKind};
        let deformed = model.step(step).is_some_and(|s| matches!(&s.procedure, Procedure::NonlinearStatic(n) if n.nonlinear_geometry));
        let revolved = model.sections().values().any(|s| matches!(s.kind, SectionKind::Axisymmetric { .. } | SectionKind::AxisymmetricShell { .. }));
        Lever { about, deformed, revolved }
    }

    /// The moment of a force `f` and a moment `m` at a point that was at `x` and moved by `u`:
    /// (x − about) × f + m. A force spread evenly round a ring leaves only its torque about the
    /// axis (Y).
    fn moment(&self, f: [f64; 3], m: [f64; 3], x: [f64; 3], u: [f64; 3]) -> [f64; 3] {
        let x: [f64; 3] = if self.deformed { std::array::from_fn(|k| x[k] + u[k]) } else { x };
        if self.revolved {
            return [0.0, m[1] - x[0] * f[2], 0.0];
        }
        let d: [f64; 3] = std::array::from_fn(|k| x[k] - self.about[k]);
        [d[1] * f[2] - d[2] * f[1] + m[0], d[2] * f[0] - d[0] * f[2] + m[1], d[0] * f[1] - d[1] * f[0] + m[2]]
    }
}

/// Σ R and Σ (x − about) × R + M over `nodes` ([`Lever::moment`]), the reaction force and moment
/// of the node of index `i` in the result's order being `reaction(i)` and its displacement
/// `displacement[i]`: {nodes, force, moment}. M is what a held rotation of a shell or a beam
/// carries.
pub(crate) fn reaction_sum(
    s: &Session,
    r: &fieldcraft_solver::StaticResult,
    reaction: &dyn Fn(usize) -> Option<([f64; 3], [f64; 3])>,
    displacement: &[[f64; 3]],
    nodes: &mut dyn Iterator<Item = u32>,
    lever: Lever,
) -> Value {
    let (mut force, mut moment, mut count) = ([0.0; 3], [0.0; 3], 0usize);
    for label in nodes {
        let (Ok(i), Some(node)) = (r.nodes.binary_search(&label), s.model.node(label)) else { continue };
        let Some((f, own)) = reaction(i) else { continue };
        for (sum, v) in force.iter_mut().zip(f) {
            *sum += v;
        }
        for (sum, v) in moment.iter_mut().zip(lever.moment(f, own, node.xyz, displacement.get(i).copied().unwrap_or_default())) {
            *sum += v;
        }
        count += 1;
    }
    json!({"nodes": count, "force": force, "moment": moment})
}

/// Most files one `results.export.vtu` writes.
pub const MAX_VTU_FILES: usize = 10_000;
/// Most bytes one `results.export.vtu` writes, over all its files.
pub const MAX_VTU_BYTES: u64 = 8 << 30;

/// One state of a result written as a `.vtu`: the end of a linear step, a mode (from 1) or a
/// frame (from 0).
#[derive(Clone, Copy, Debug, PartialEq)]
enum State {
    Final,
    Mode(usize),
    Frame(usize),
}

fn too_big(bytes: u64) -> EngineError {
    EngineError::Params(format!(
        "the export would write about {bytes} bytes; at most {MAX_VTU_BYTES} (8 GiB) are written: choose `frames: \"last\"` or a single file"
    ))
}

/// The least bytes the arrays of a lattice frame of `cells` cells take in its file: velocity, pressure, what else
/// the frame has, and the solid flag. A number takes at least `0.0` and a space in ASCII, a flag its digit; base64 writes three bytes
/// as four characters.
fn lattice_bytes(f: &fieldcraft_lbm::Frame, cells: usize, encoding: fieldcraft_io::vtk::Encoding) -> u64 {
    let numbers = 4 + [&f.temperature, &f.fill, &f.density].iter().filter(|v| !v.is_empty()).count() as u64;
    let cells = cells as u64;
    match encoding {
        fieldcraft_io::vtk::Encoding::Base64 => cells.saturating_mul(numbers * 4 + 1).saturating_mul(4) / 3,
        fieldcraft_io::vtk::Encoding::Ascii => cells.saturating_mul(numbers * 4 + 2),
    }
}

/// Frame `k` of a fluid step on a lattice as a `.vti` in `display`, with its time.
fn lattice_frame(
    r: &fieldcraft_lbm::FluidResult,
    k: usize,
    display: &fieldcraft_model::units::DisplaySystem,
    encoding: fieldcraft_io::vtk::Encoding,
) -> Result<(f64, String)> {
    use fieldcraft_io::vtk::{self, CellGrid, CellValues};
    use fieldcraft_model::units::Quantity as Q;
    let f = r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {k}", r.step)))?;
    let shown = |q: Q, v: f64| display.express(q, v).map_err(|e| EngineError::Params(format!("frame {k} of step `{}`: {e}", r.step)));
    let single = |q: Q, values: &mut dyn Iterator<Item = f64>| values.map(|v| Ok(shown(q, v)? as f32)).collect::<Result<Vec<f32>>>();
    let scalar = |q: Q, values: &[f32]| {
        Ok::<_, EngineError>(CellValues::Numbers { components: 1, values: single(q, &mut values.iter().map(|v| f64::from(*v)))? })
    };
    let velocity = single(Q::Velocity, &mut f.velocity.iter().flatten().map(|v| f64::from(*v)))?;
    let mut arrays = vec![
        ("velocity", CellValues::Numbers { components: 3, values: velocity }),
        ("pressure", scalar(Q::Pressure, &f.pressure)?),
        ("solid", CellValues::Flags(r.solid.iter().map(|s| u8::from(*s)).collect())),
    ];
    let mut units = vec![("Points", Q::Length), ("velocity", Q::Velocity), ("pressure", Q::Pressure), ("time", Q::Time)];
    if !f.temperature.is_empty() {
        arrays.push(("temperature", CellValues::Numbers { components: 1, values: single(Q::Temperature, &mut r.temperatures(f).into_iter())? }));
        units.push(("temperature", Q::Temperature));
    }
    if !f.fill.is_empty() {
        arrays.push(("fill", CellValues::Numbers { components: 1, values: f.fill.clone() }));
    }
    if !f.density.is_empty() {
        arrays.push(("density", scalar(Q::Density, &f.density)?));
        units.push(("density", Q::Density));
    }
    let units: Vec<(String, String)> = units.into_iter().map(|(name, q)| (name.to_string(), display.symbol(q).to_string())).collect();
    let [x, y, z] = r.grid.origin;
    let origin = [shown(Q::Length, x)?, shown(Q::Length, y)?, shown(Q::Length, z)?];
    let grid = CellGrid { origin, spacing: shown(Q::Length, r.grid.spacing)?, cells: r.grid.cells };
    let time = shown(Q::Time, f.time)?;
    Ok((time, vtk::write_vti(&grid, &arrays, &[("time", time)], encoding, &units, MAX_VTU_BYTES)?))
}

fn export_vtu(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_io::vtk::{self, Encoding};
    let step = step_for(s, p, Want::Mesh("results.export.vtu"))?;
    let mode: Option<usize> = opt(p, "mode")?;
    let last_only = match opt::<String>(p, "frames")?.as_deref() {
        None | Some("all") => false,
        Some("last") => true,
        Some(_) => return Err(EngineError::invalid("frames", "must be \"all\" or \"last\"")),
    };
    let encoding = match opt::<String>(p, "encoding")?.as_deref() {
        None | Some("ascii") => Encoding::Ascii,
        Some("binary") => Encoding::Base64,
        Some(_) => return Err(EngineError::invalid("encoding", "must be \"ascii\" or \"binary\"")),
    };
    let sliced = opt::<bool>(p, "slice")?.unwrap_or(false);
    let path = super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?;
    let target = std::path::Path::new(&path);
    let extension = target.extension().map(|e| e.to_string_lossy().to_ascii_lowercase());
    let series = match extension.as_deref() {
        Some("vtu" | "vti") => false,
        Some("pvd") => true,
        _ => {
            return Err(EngineError::Params(
                "`path` must end in .vtu (one file; .vti for a fluid step on a lattice) or .pvd (a series of them)".into(),
            ));
        }
    };
    let r = match s.latest_result(&step) {
        Some((_, false)) => return Err(EngineError::Params(format!("the model changed since step `{step}` was solved; solve it again"))),
        Some((r, true)) => std::sync::Arc::clone(r),
        None => return Err(EngineError::Params(format!("step `{step}` has no result; solve it first"))),
    };
    // A lattice's cells are a uniform grid, written as image data; every other result is a mesh.
    let lattice = match r.kind() {
        Kind::Fluid(f) => Some(f),
        _ => None,
    };
    let kind = if lattice.is_some() { "vti" } else { "vtu" };
    if !series && extension.as_deref() != Some(kind) {
        return Err(EngineError::invalid("path", format!("must end in .{kind} (one file) or .pvd (a series) for step `{step}`")));
    }
    let frames = |n: usize, what: &str| -> Result<Vec<State>> {
        let last = n.checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{step}` has no {what}")))?;
        Ok(if series && !last_only { (0..n).map(State::Frame).collect() } else { vec![State::Frame(last)] })
    };
    if mode.is_some() && r.kind().modal().is_none() {
        return Err(EngineError::invalid("mode", "is for frequency and buckling steps"));
    }
    let states: Vec<State> = match r.kind() {
        Kind::Fluid(f) => frames(f.frames.len(), "frames")?,
        Kind::Cavity(_) => return Err(EngineError::Params("cavity results are not written to VTU files yet".into())),
        Kind::Harmonic(_) => return Err(EngineError::Params("harmonic results are not written to VTU files yet".into())),
        Kind::Magnetostatic(_) => return Err(EngineError::Params("magnetostatic results are not written to VTU files yet".into())),
        Kind::Driven(d) => return Err(crate::results::no_nodal_field(&d.step)),
        Kind::Static(st) => match &st.nonlinear {
            Some(h) if !h.frames.is_empty() => frames(h.frames.len(), "frames")?,
            _ => vec![State::Final],
        },
        Kind::Frequency(_) | Kind::Buckling(_) => {
            let count = r.kind().modes().unwrap_or(0);
            match mode {
                Some(m) if m == 0 || m > count => {
                    return Err(EngineError::invalid("mode", format!("step `{step}` has modes 1 to {count}")));
                }
                Some(m) => vec![State::Mode(m)],
                None if series && !last_only => (1..=count).map(State::Mode).collect(),
                None if count == 0 => return Err(EngineError::Params(format!("step `{step}` has no modes"))),
                None => vec![State::Mode(1)],
            }
        }
        Kind::Explicit(e) => frames(e.frames.len(), "field frames")?,
        Kind::Heat(h) => frames(h.frames.len(), "temperatures")?,
        Kind::FluidFv(f) => frames(f.frames.len(), "frames")?,
    };
    if states.len() > MAX_VTU_FILES {
        return Err(EngineError::Params(format!("step `{step}` has {} frames; at most {MAX_VTU_FILES} files are written", states.len())));
    }

    // Written in the display system, its units named in each file.
    let display = s.units().clone();
    // A finite-volume step is written as its cells, with their nodes.
    let fv = match r.as_ref() {
        crate::StepResult::FluidFv(f) => Some(f.as_ref()),
        _ => None,
    };
    // Or the slice shown through them, as a mesh of its own.
    let cut = match (sliced, fv) {
        (false, _) => None,
        (true, None) => return Err(EngineError::invalid("slice", "is for finite-volume fluid steps")),
        (true, Some(f)) => {
            // With contours off the slice is kept, not drawn.
            let view = s.results_view.as_ref().filter(|v| v.step == step && v.contour.is_some());
            let plane = view.and_then(|v| v.flow.as_ref()?.slice.as_ref()?.plane(&crate::fv::flow::bounds(&s.model, f)));
            let plane = plane.ok_or_else(|| EngineError::invalid("slice", format!("step `{step}` shows no slice: place one with results.slice")))?;
            Some(crate::fv::flow::cut_mesh(&crate::fv::flow::cut(&s.model, f, plane, &s.hidden_elements()))?)
        }
    };
    let converted = match (&cut, fv) {
        (Some(c), _) => c.model.converted(&|q, v| display.express(q, v).ok())?,
        (None, Some(f)) => fluid_forces::cell_model(&s.model, f)?.converted(&|q, v| display.express(q, v).ok())?,
        (None, None) => s.model.converted(&|q, v| display.express(q, v).ok())?,
    };
    let model = &converted;
    let (nodes, elements) = vtk::points_and_cells(model);
    let (points, cells) = match lattice {
        Some(f) => {
            let points = f.grid.cells.iter().try_fold(1usize, |a, n| a.checked_mul(n.checked_add(1)?));
            (points.ok_or_else(|| EngineError::Params(format!("step `{step}`'s grid has too many points to write")))?, f.grid.len())
        }
        None => (nodes.len(), elements.len()),
    };
    if let Some(f) = lattice {
        // The frames of a big lattice are refused before one is built; each has its own fields.
        let least = states
            .iter()
            .filter_map(|state| if let State::Frame(k) = state { f.frames.get(*k) } else { None })
            .fold(0u64, |sum, frame| sum.saturating_add(lattice_bytes(frame, cells, encoding)));
        if least > MAX_VTU_BYTES {
            return Err(too_big(least));
        }
    }
    let build = |state: State| -> Result<(f64, String)> {
        if let (Some(f), State::Frame(k)) = (lattice, state) {
            return lattice_frame(f, k, &display, encoding);
        }
        let (time, fields, data, units) = match (fv, state) {
            (Some(f), State::Frame(k)) => match &cut {
                Some(c) => fluid_forces::slice_fields(&s.model, f, &c.points, k, &display)?,
                None => fluid_forces::frame_fields(f, k, &display)?,
            },
            _ => vtu_fields(&r, state, &nodes, &elements, &display),
        };
        let data: Vec<(&str, f64)> = data.iter().map(|(n, v)| (*n, *v)).collect();
        Ok((time, vtk::write_vtu_in(model, &fields, &data, encoding, &units)?))
    };
    // The last state has the most fields: its size times the count estimates the output before
    // anything is written (a lattice's frames were summed above); the files are counted as they are
    // written too, since another frame's numbers can be longer in ASCII.
    let Some(&last) = states.last() else { return Err(EngineError::Params(format!("step `{step}` has nothing to write"))) };
    let sample = build(last)?;
    let estimate = (sample.1.len() as u64).saturating_mul(if lattice.is_some() { 1 } else { states.len() as u64 });
    if estimate > MAX_VTU_BYTES {
        return Err(too_big(estimate));
    }

    let mut bytes = 0u64;
    let mut files = Vec::with_capacity(states.len() + 1);
    if series {
        let stem = target.file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let dir = target.parent().unwrap_or(std::path::Path::new(""));
        let mut entries: Vec<(f64, String)> = Vec::with_capacity(states.len());
        // All beside their places first: a series that turns out too big, or fails, leaves an earlier one as it was.
        let mut staged = Vec::with_capacity(states.len() + 1);
        // They are all kept until then, so they must fit together (in a browser page).
        let mut replaced = 0u64;
        let mut fits = |file: &std::path::Path, bytes: u64| -> Result<()> {
            let (free, old) = fieldcraft_io::fs::free(file);
            replaced = replaced.saturating_add(old);
            if bytes > free.saturating_add(replaced) {
                return Err(EngineError::Params(format!(
                    "the export takes more than the {free} bytes free in this browser page: choose `frames: \"last\"` or a single file"
                )));
            }
            Ok(())
        };
        for (k, &state) in states.iter().enumerate() {
            let name = format!("{stem}_{k:04}.{kind}");
            let file = dir.join(&name);
            let built = if state == last { None } else { Some(build(state)?) };
            let (time, text) = built.as_ref().map_or((sample.0, sample.1.as_str()), |(t, x)| (*t, x.as_str()));
            bytes = bytes.saturating_add(text.len() as u64);
            if bytes > MAX_VTU_BYTES {
                return Err(too_big(bytes));
            }
            fits(&file, bytes)?;
            staged.push(fieldcraft_io::fs::stage_output(&file, text.as_bytes())?);
            entries.push((time, name));
            files.push(file.to_string_lossy().into_owned());
        }
        let list: Vec<(f64, &str)> = entries.iter().map(|(t, n)| (*t, n.as_str())).collect();
        let collection = vtk::pvd(&list);
        bytes = bytes.saturating_add(collection.len() as u64);
        if bytes > MAX_VTU_BYTES {
            return Err(too_big(bytes));
        }
        fits(target, bytes)?;
        staged.push(fieldcraft_io::fs::stage_output(target, collection.as_bytes())?);
        // The collection last, once every file it names is there.
        for file in staged {
            file.commit()?;
        }
    } else {
        fieldcraft_io::fs::write_output(target, sample.1.as_bytes())?;
        bytes = sample.1.len() as u64;
    }
    files.push(path.clone());
    Ok(json!({"files": files, "bytes": bytes, "points": points, "cells": cells, "units": display.label(), "display_units": display.label()}))
}

/// A stress (xx, yy, zz, xy, xz, yz) in VTK's symmetric tensor order (XX, YY, ZZ, XY, YZ, XZ).
fn vtk_tensor(t: &[f64; 6]) -> [f64; 6] {
    [t[0], t[1], t[2], t[3], t[5], t[4]]
}

/// Values given per label (`labels` sorted, as a result's nodes and elements are) spread over
/// `order` (the points' or cells' labels): `N` components each, 0 where a label has none.
fn spread<const N: usize>(order: &[u32], labels: &[u32], values: &[[f64; N]]) -> Vec<f64> {
    let mut out = vec![0.0; order.len() * N];
    for (label, v) in labels.iter().zip(values) {
        if let Ok(i) = order.binary_search(label)
            && let Some(slot) = out.get_mut(i * N..(i + 1) * N)
        {
            slot.copy_from_slice(v);
        }
    }
    out
}

fn scalars(values: &[f64]) -> Vec<[f64; 1]> {
    values.iter().map(|v| [*v]).collect()
}

/// The fields of one state of a result, its time (load factor, mode number), its field data and
/// the units of each, every value in `display`.
fn vtu_fields(
    r: &crate::StepResult,
    state: State,
    nodes: &[u32],
    elements: &[u32],
    display: &fieldcraft_model::DisplaySystem,
) -> (f64, Vec<fieldcraft_io::vtk::Field>, Vec<(&'static str, f64)>, Vec<(String, String)>) {
    use crate::results::Quantity as Q;
    use fieldcraft_io::vtk::{Field, Location};
    let mut fields = Vec::new();
    let mut data = Vec::new();
    let mut units = vec![("Points".to_string(), display.symbol(Q::Length).to_string())];
    // A field's values in `display`: a quantity, a factor (a mode shape), or as they are.
    enum Unit {
        Of(Q),
        Factor(f64),
        Plain,
    }
    let heat = matches!(r.kind(), Kind::Heat(_));
    let mut add = |name: &str, location: Location, components: usize, mut values: Vec<f64>, integer: bool| {
        let unit = match name {
            "displacement" => Unit::Of(Q::Length),
            "rotation" => Unit::Of(Q::Angle),
            "reaction" if heat => Unit::Of(Q::Power),
            "reaction" => Unit::Of(Q::Force),
            "stress" | "von_mises" => Unit::Of(Q::Pressure),
            "temperature" => Unit::Of(Q::Temperature),
            "velocity" => Unit::Of(Q::Velocity),
            "heat_flux" => Unit::Of(Q::HeatFlux),
            "mode_shape" => Unit::Factor(crate::results::mode_scale(r, display).0),
            _ => Unit::Plain,
        };
        match unit {
            Unit::Of(q) => {
                // A node without a result keeps its 0 (`has_result` says which).
                for v in values.iter_mut().filter(|v| **v != 0.0) {
                    *v = crate::results::shown(q, *v, display);
                }
                units.push((name.to_string(), display.symbol(q).to_string()));
            }
            Unit::Factor(k) => values.iter_mut().for_each(|v| *v *= k),
            Unit::Plain => {}
        }
        fields.push(Field { name: name.into(), location, components, values, integer });
    };
    let on = |labels: &[u32]| -> Vec<f64> { nodes.iter().map(|n| if labels.binary_search(n).is_ok() { 1.0 } else { 0.0 }).collect() };
    add("has_result", Location::Point, 1, on(r.nodes()), true);
    let point = Location::Point;
    let cell = Location::Cell;
    let time = match (r.kind(), state) {
        (Kind::Static(st), _) => {
            let frame = match (state, &st.nonlinear) {
                // The final state's own fields only on the frame that is that state (a frame cap may
                // have stopped the frames before it).
                (State::Frame(k), Some(h)) => {
                    h.frames.get(k).map(|f| (f.load_factor, f.displacement.as_slice(), h.is_final_frame(k, &st.displacement), f))
                }
                _ => None,
            };
            let (time, displacement, last, frame_fields) = match frame {
                Some((time, displacement, last, f)) => (time, displacement, last, Some(f)),
                None => (0.0, st.displacement.as_slice(), true, None),
            };
            let frame_stress = frame_fields.map_or(&[][..], |f| f.stress.as_slice());
            add("displacement", point, 3, spread(nodes, &st.nodes, displacement), false);
            if last {
                if !st.shells.is_empty() || !st.beams.is_empty() {
                    add("rotation", point, 3, spread(nodes, &st.nodes, &st.rotation), false);
                }
                add("reaction", point, 3, spread(nodes, &st.nodes, &st.reaction), false);
            }
            // The final stress on the last state, a nonlinear frame's own before it (#205).
            let (stress, von_mises) = if last {
                (st.stress.as_slice(), std::borrow::Cow::Borrowed(st.von_mises.as_slice()))
            } else {
                (frame_stress, std::borrow::Cow::Owned(frame_stress.iter().map(fieldcraft_fem::von_mises).collect()))
            };
            if !stress.is_empty() {
                let stress: Vec<[f64; 6]> = stress.iter().map(vtk_tensor).collect();
                add("stress", point, 6, spread(nodes, &st.nodes, &stress), false);
                add("von_mises", point, 1, spread(nodes, &st.nodes, &scalars(&von_mises)), false);
            }
            // The equivalent plastic strain, as the stress: averaged at the nodes, and per element
            // the largest at its integration points.
            let frame_plastic = frame_fields.filter(|_| !last);
            let plastic = frame_plastic.map_or(&st.plastic_strain, |f| &f.plastic_strain);
            if !plastic.is_empty() {
                add("plastic_strain", point, 1, spread(nodes, &st.nodes, &scalars(plastic)), false);
                let largest = |p: &[f64]| [p.iter().copied().fold(0.0, f64::max)];
                let largest: Vec<[f64; 1]> = match frame_plastic {
                    Some(f) => f.element_plastic_strain.iter().map(|p| largest(p)).collect(),
                    None => st.elements.iter().map(|e| largest(&e.plastic_strain)).collect(),
                };
                let labels: Vec<u32> = st.elements.iter().map(|e| e.label).collect();
                add("plastic_strain_max", cell, 1, spread(elements, &labels, &largest), false);
            }
            if let Some(t) = st.temperature.as_ref().filter(|_| last) {
                add("temperature", point, 1, spread(nodes, &st.nodes, &scalars(t)), false);
            }
            if st.nonlinear.is_some() {
                data.push(("load_factor", time));
            }
            time
        }
        (kind @ (Kind::Frequency(_) | Kind::Buckling(_)), State::Mode(m)) => {
            if let Some(modal) = kind.modal()
                && let Some(mode) = m.checked_sub(1).and_then(|k| modal.modes.get(k))
            {
                add("mode_shape", point, 3, spread(nodes, modal.nodes, &mode.shape), false);
                data.push(("mode", m as f64));
                if modal.buckling {
                    // The eigenvalue of a buckling mode is the dimensionless load factor λ: no unit,
                    // and no frequency (zero for a buckling mode).
                    data.push(("load_factor", mode.eigenvalue));
                } else {
                    data.extend([
                        ("frequency", crate::results::shown(Q::Frequency, mode.frequency, display)),
                        ("eigenvalue", crate::results::shown(Q::Eigenvalue, mode.eigenvalue, display)),
                    ]);
                }
            }
            m as f64
        }
        (Kind::Explicit(e), State::Frame(k)) => {
            let Some(f) = e.frames.get(k) else { return (0.0, fields, data, units) };
            if !f.displacement.is_empty() {
                add("displacement", point, 3, spread(nodes, &e.nodes, &f.displacement), false);
            }
            if !f.velocity.is_empty() {
                add("velocity", point, 3, spread(nodes, &e.nodes, &f.velocity), false);
            }
            if !f.stress.is_empty() {
                let stress: Vec<[f64; 6]> = f.stress.iter().map(vtk_tensor).collect();
                add("stress", cell, 6, spread(elements, &e.elements, &stress), false);
            }
            if !f.plastic_strain.is_empty() {
                add("plastic_strain", cell, 1, spread(elements, &e.elements, &scalars(&f.plastic_strain)), false);
            }
            if !f.damage.is_empty() {
                add("damage", cell, 1, spread(elements, &e.elements, &scalars(&f.damage)), false);
            }
            if !f.failed.is_empty() {
                let eroded: Vec<[f64; 1]> = f.failed.iter().map(|&b| [if b { 1.0 } else { 0.0 }]).collect();
                add("eroded", cell, 1, spread(elements, &e.elements, &eroded), true);
            }
            let time = crate::results::shown(Q::Time, f.time, display);
            data.push(("time", time));
            time
        }
        (Kind::Heat(h), State::Frame(k)) => {
            let time = crate::results::shown(Q::Time, h.times.get(k).copied().unwrap_or(0.0), display);
            if let Some(t) = h.frames.get(k) {
                add("temperature", point, 1, spread(nodes, &h.nodes, &scalars(t)), false);
            }
            if k + 1 == h.frames.len() && !h.flux.is_empty() {
                add("heat_flux", point, 3, spread(nodes, &h.nodes, &h.flux), false);
            }
            data.push(("time", time));
            time
        }
        _ => 0.0,
    };
    for (name, q) in [("frequency", Q::Frequency), ("eigenvalue", Q::Eigenvalue), ("time", Q::Time)] {
        if data.iter().any(|(n, _)| *n == name) {
            units.push((name.to_string(), display.symbol(q).to_string()));
        }
    }
    (time, fields, data, units)
}

fn export_csv(s: &mut Session, p: &Value) -> Result<Value> {
    let what: String = super::req(p, "what")?;
    let path = super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?;
    let display = s.units().clone();
    let fv = fluid_forces::is_fv_step(s, p)?;
    let (step, table) = match what.as_str() {
        "forces" if fv => fluid_forces::forces_table(s, p, &display).map(|(step, t)| (json!(step), t))?,
        "probe" if fv => fluid_forces::probe_table(s, p, &display).map(|(step, t)| (json!(step), t))?,
        "probe" => {
            let r = super::solve::probe(s, p)?;
            let position = |label: u32| s.model.node(label).map(|n| crate::results::shown_all(crate::results::Quantity::Length, n.xyz, &display));
            (r.get("step").cloned().unwrap_or(Value::Null), probe_table(&r, &position, &display)?)
        }
        "reactions" => {
            let r = reactions(s, p)?;
            if r.get("stale").and_then(Value::as_bool).unwrap_or(false) {
                let step = r.get("step").and_then(Value::as_str).unwrap_or_default();
                return Err(EngineError::Params(format!(
                    "the result of step `{step}` is stale (the model changed since it was solved); solve it again"
                )));
            }
            let mut r = r;
            crate::units::convert_reply("results.reactions", &mut r, crate::units::si(), &display)?;
            (r.get("step").cloned().unwrap_or(Value::Null), reactions_table(&r, &display))
        }
        _ => return Err(EngineError::Params("`what` must be \"probe\" or \"reactions\", or \"forces\" for a finite-volume step".into())),
    };
    let text = table.csv();
    fieldcraft_io::fs::write_output(std::path::Path::new(&path), text.as_bytes())?;
    Ok(
        json!({"path": path, "rows": table.rows.len(), "columns": table.header, "step": step, "units": display.label(), "display_units": display.label()}),
    )
}

/// A table of cells (a number, text, or empty) under a header, written as CSV.
pub(super) struct Table {
    pub(super) header: Vec<String>,
    pub(super) rows: Vec<Vec<Cell>>,
}

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Cell {
    Number(f64),
    Text(String),
    Empty,
}

impl Table {
    /// RFC 4180: comma-separated, CRLF line ends, a field with a comma, quote or line break in
    /// quotes (its quotes doubled); numbers in Rust's shortest round-trip form.
    pub(super) fn csv(&self) -> String {
        let field = |s: &str| if s.contains([',', '"', '\r', '\n']) { format!("\"{}\"", s.replace('"', "\"\"")) } else { s.to_string() };
        let mut out = String::new();
        let line = |cells: Vec<String>, out: &mut String| {
            out.push_str(&cells.join(","));
            out.push_str("\r\n");
        };
        line(self.header.iter().map(|h| field(h)).collect(), &mut out);
        for row in &self.rows {
            let cells = row
                .iter()
                .map(|c| match c {
                    Cell::Number(v) => format!("{v}"),
                    Cell::Text(t) => field(t),
                    Cell::Empty => String::new(),
                })
                .collect();
            line(cells, &mut out);
        }
        out
    }

    /// Rows of named cells into a table whose columns are every name that has a value, in the
    /// order first met; a column no row has a value in is left out.
    fn from_named(rows: Vec<Vec<(String, Cell)>>) -> Table {
        let mut header: Vec<String> = Vec::new();
        for row in &rows {
            for (name, c) in row {
                if *c != Cell::Empty && !header.contains(name) {
                    header.push(name.clone());
                }
            }
        }
        let rows = rows
            .into_iter()
            .map(|row| header.iter().map(|h| row.iter().find(|(n, _)| n == h).map_or(Cell::Empty, |(_, c)| c.clone())).collect())
            .collect();
        Table { header, rows }
    }
}

/// A column name with its unit: `ux [mm]`.
fn titled(name: &str, unit: Option<&str>) -> String {
    match unit {
        Some(u) => format!("{name} [{u}]"),
        None => name.to_string(),
    }
}

/// The CSV columns of a quantity of a probe's node entry: a vector's components (and a
/// displacement's magnitude), a stress tensor's six components, a scalar under its own name;
/// each with `unit`.
fn quantity_cells(key: &str, v: &Value, unit: Option<&str>, out: &mut Vec<(String, Cell)>) {
    const VECTORS: [(&str, &[&str]); 7] = [
        ("displacement", &["ux", "uy", "uz"]),
        ("rotation", &["rx", "ry", "rz"]),
        ("reaction", &["rfx", "rfy", "rfz"]),
        ("reaction_moment", &["rmx", "rmy", "rmz"]),
        ("velocity", &["vx", "vy", "vz"]),
        ("shape", &["ux", "uy", "uz", "rx", "ry", "rz"]),
        ("stress", &["s_xx", "s_yy", "s_zz", "s_xy", "s_xz", "s_yz"]),
    ];
    match v {
        Value::Number(n) => out.push((titled(key, unit), n.as_f64().map_or(Cell::Empty, Cell::Number))),
        Value::Array(items) if items.iter().all(Value::is_number) => {
            let nums: Vec<f64> = items.iter().filter_map(Value::as_f64).collect();
            let names: Vec<String> = match VECTORS.iter().find(|(k, _)| *k == key) {
                Some((_, n)) if n.len() == nums.len() => n.iter().map(|s| (*s).to_string()).collect(),
                _ => (1..=nums.len()).map(|i| format!("{key}_{i}")).collect(),
            };
            out.extend(names.into_iter().map(|n| titled(&n, unit)).zip(nums.iter().map(|&x| Cell::Number(x))));
            if key == "displacement" && nums.len() == 3 {
                out.push((titled("u_mag", unit), Cell::Number(nums.iter().map(|x| x * x).sum::<f64>().sqrt())));
            }
        }
        _ => {}
    }
}

/// `solve.probe`'s reply (in the display system, with its `units`) as a table: a row per node
/// with its label, undeformed position and the quantities the step has, the units in the header.
fn probe_table(r: &Value, position: &dyn Fn(u32) -> Option<[f64; 3]>, display: &fieldcraft_model::DisplaySystem) -> Result<Table> {
    let length = display.symbol(fieldcraft_model::units::Quantity::Length).to_string();
    let unit_of = |key: &str| r.get("units").and_then(|u| u.get(key)).and_then(Value::as_str).map(str::to_string);
    let nodes = r.get("nodes").and_then(Value::as_array).ok_or_else(|| EngineError::Params("the probe has no node results to export".into()))?;
    let rows = nodes
        .iter()
        .map(|e| {
            let label = e.get("node").and_then(Value::as_u64).and_then(|n| u32::try_from(n).ok());
            let mut row = vec![("node".to_string(), label.map_or(Cell::Empty, |l| Cell::Number(f64::from(l))))];
            if let Some(name) = e.get("reference_point").and_then(Value::as_str) {
                row.push(("reference_point".into(), Cell::Text(name.to_string())));
            }
            // A grid solve's point is on a face of a body, where the reply says, not a mesh node.
            if let Some(face) = e.get("face").and_then(Value::as_str) {
                let body = e.get("body").and_then(Value::as_str).unwrap_or_default();
                row.push(("body".into(), Cell::Text(body.to_string())));
                row.push(("face".into(), Cell::Text(face.to_string())));
            }
            let xyz = label.and_then(position).or_else(|| e.get("xyz").and_then(super::xyz_value));
            for (k, axis) in ["x", "y", "z"].iter().enumerate() {
                row.push((titled(axis, Some(&length)), xyz.and_then(|p| p.get(k).copied()).map_or(Cell::Empty, Cell::Number)));
            }
            if let Some(o) = e.as_object() {
                for (k, v) in o.iter().filter(|(k, _)| !matches!(k.as_str(), "node" | "reference_point" | "xyz" | "distance")) {
                    quantity_cells(k, v, unit_of(k).as_deref(), &mut row);
                }
            }
            row
        })
        .collect();
    Ok(Table::from_named(rows))
}

/// `results.reactions`' reply (in `display`) as a table: a row per set, the total and the
/// applied load, the units in the header.
fn reactions_table(r: &Value, display: &fieldcraft_model::DisplaySystem) -> Table {
    use fieldcraft_model::units::Quantity;
    let (force, moment) = (display.symbol(Quantity::Force).to_string(), display.symbol(Quantity::Moment).to_string());
    let row = |name: &str, e: &Value| {
        let mut row = vec![("set".to_string(), Cell::Text(name.to_string()))];
        row.push(("nodes".into(), e.get("nodes").and_then(Value::as_f64).map_or(Cell::Empty, Cell::Number)));
        // A grid solve's reactions are per supported face.
        row.push(("faces".into(), e.get("faces").and_then(Value::as_f64).map_or(Cell::Empty, Cell::Number)));
        for (key, names, unit) in [("force", ["fx", "fy", "fz"], &force), ("moment", ["mx", "my", "mz"], &moment)] {
            let v = e.get(key).and_then(Value::as_array);
            for (k, n) in names.iter().enumerate() {
                row.push((titled(n, Some(unit)), v.and_then(|a| a.get(k)).and_then(Value::as_f64).map_or(Cell::Empty, Cell::Number)));
            }
        }
        row
    };
    let mut rows: Vec<Vec<(String, Cell)>> = r
        .get("sets")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|e| row(e.get("set").and_then(Value::as_str).unwrap_or_default(), e))
        .collect();
    for p in r.get("reference_points").and_then(Value::as_array).into_iter().flatten() {
        // A set can have the same name.
        let name = format!("reference point {}", p.get("name").and_then(Value::as_str).unwrap_or_default());
        rows.push(row(&name, p));
    }
    for g in r.get("ground").and_then(Value::as_array).into_iter().flatten() {
        rows.push(row(g.get("name").and_then(Value::as_str).unwrap_or_default(), g));
    }
    rows.push(row("total", r.get("total").unwrap_or(&Value::Null)));
    if let Some(applied) = r.get("applied").filter(|a| a.is_array()) {
        rows.push(row("applied", &json!({"force": applied})));
    }
    Table::from_named(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::solve::tests::cantilever;

    /// #1305: a plastic bar's frames write the equivalent plastic strain at the nodes and, per
    /// element, the largest at its integration points: none before it yields, the closed-form
    /// 0.004 E/(E + H) at the peak of its load path.
    #[test]
    fn vtu_frames_carry_the_plastic_strain() {
        let dir = scratch("plastic");
        let mut s = Session::default();
        crate::cmd::solve::tests::chained_bar(&mut s);
        s.run_script(&json!([
            {"command": "model.step.delete", "params": {"name": "Service"}},
            {"command": "model.step.edit", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 0.25, "max_increment": 0.25, "load_path": [[0, 0], [0.5, 1], [1, 0.4]]}, "output": ["displacement", "reaction_force", "stress", "plastic_strain"]}},
        ]))
        .unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Preload"})).unwrap();
        let pvd = dir.join("bar.pvd").to_string_lossy().into_owned();
        s.execute("results.export.vtu", &json!({"step": "Preload", "path": pvd})).unwrap();
        let peak = 0.004 * 200_000.0 / 202_000.0;
        let frame = |k: usize| std::fs::read_to_string(dir.join(format!("bar_{k:04}.vtu"))).unwrap();
        let (start, top) = (frame(0), frame(2));
        assert!(vtu_array(&start, "plastic_strain").iter().chain(&vtu_array(&start, "plastic_strain_max")).all(|v| *v == 0.0));
        for v in vtu_array(&top, "plastic_strain").into_iter().chain(vtu_array(&top, "plastic_strain_max")) {
            assert!((v - peak).abs() < 1e-9, "{v} against {peak}");
        }
        let cells = top.find("<CellData").map(|at| &top[at..]).unwrap_or_default();
        assert!(cells.contains("Name=\"plastic_strain_max\""), "cell data per element");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The numbers of the first `DataArray` called `name` in a written `.vtu`.
    fn vtu_array(xml: &str, name: &str) -> Vec<f64> {
        let at = xml.find(&format!("Name=\"{name}\"")).unwrap_or_else(|| panic!("no array {name}"));
        let start = at + xml[at..].find('>').unwrap() + 1;
        let end = start + xml[start..].find("</DataArray>").unwrap();
        xml[start..end].split_whitespace().map(|t| t.parse().unwrap()).collect()
    }

    fn scratch(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("fieldcraft-vtu-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// A mesh reader passes over a driven step, which holds no nodal field, even when it is the
    /// step shown; named, the driven step is refused with the commands that read it, and nothing
    /// is written.
    #[test]
    fn a_mesh_reader_passes_over_a_driven_step() {
        let mut guide = Session::default();
        crate::cmd::solve::tests::copper_guide(&mut guide);
        guide.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        let driven = crate::StepResult::clone(guide.latest_result("Sweep").unwrap().0);
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s.store_result(driven.clone());
        s.results_view = Some(ResultsView::for_result(&driven, &s.model));
        assert_eq!(step_for(&s, &json!({}), Want::Mesh("results.export.vtu")).unwrap(), "Load");
        let dir = scratch("driven");
        let out = dir.join("sweep.vtu").to_string_lossy().into_owned();
        let e = s.execute("results.export.vtu", &json!({"step": "Sweep", "path": out})).unwrap_err().to_string();
        assert!(e.contains("driven step") && e.contains("results.sparameters"), "{e}");
        assert!(std::fs::metadata(&out).is_err(), "nothing is written");
        s.execute("results.export.vtu", &json!({"path": out})).unwrap();
        assert!(std::fs::metadata(&out).is_ok(), "the static step is written");
    }

    /// A driven result stored over a view that contours the same step's nodal field clears the
    /// contour: the report then names no field the result does not have.
    #[test]
    fn a_driven_result_clears_its_view_contour() {
        let mut s = Session::default();
        crate::cmd::solve::tests::copper_guide(&mut s);
        s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        let driven = crate::StepResult::clone(s.latest_result("Sweep").unwrap().0);
        s.results_view.as_mut().unwrap().contour = Some(Field::Displacement);
        s.store_result(driven);
        assert_eq!(s.results_view.as_ref().unwrap().contour, None);
        let report = s.results_report();
        assert!(report.get("contour_unavailable").is_none(), "{report}");
        // Its contour form offers `none` alone, not every field.
        assert_eq!(Field::form_choices(&s, Some("Sweep")), Some((vec!["none"], "none")));
    }

    #[test]
    fn export_vtu_writes_a_static_step_and_its_modes() {
        let dir = scratch("static");
        let out = dir.join("out.vtu").to_string_lossy().into_owned();
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        let e = s.execute("results.export.vtu", &json!({"step": "Load", "path": out})).unwrap_err().to_string();
        assert!(e.contains("Needs a solved step"), "{e}");
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let reply = s.execute("results.export.vtu", &json!({"step": "Load", "path": out})).unwrap();
        let xml = std::fs::read_to_string(&out).unwrap();
        assert_eq!(reply["points"], s.model.nodes().len());
        assert_eq!(reply["cells"], s.model.elements().len());
        assert_eq!(reply["bytes"], xml.len());
        assert!(xml.contains(&format!("NumberOfPoints=\"{}\"", s.model.nodes().len())));

        // The tip node's displacement is the probe's, at the node's point.
        let labels = vtu_array(&xml, "node_label");
        let u = vtu_array(&xml, "displacement");
        let r = s.result("Load").unwrap().clone();
        let Kind::Static(st) = r.kind() else { panic!() };
        let (k, tip) = st.displacement.iter().enumerate().max_by(|a, b| a.1[2].abs().total_cmp(&b.1[2].abs())).unwrap();
        let tip_label = st.nodes[k];
        let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [tip_label]})).unwrap();
        let i = labels.iter().position(|&l| l == f64::from(tip_label)).unwrap();
        // The file is in the display system (mm, MPa), as the probe is, and says so.
        let display = s.units().clone();
        assert!(xml.contains("<!-- units: Points mm; displacement mm;") && xml.contains("stress MPa"), "{}", &xml[..200]);
        let tip = crate::results::shown_all(crate::results::Quantity::Length, *tip, &display);
        assert_eq!(&u[3 * i..3 * i + 3], tip.as_slice());
        assert_eq!(
            probe["nodes"][0]["displacement"].as_array().map(|a| a.iter().filter_map(Value::as_f64).collect::<Vec<_>>()),
            Some(tip.to_vec()),
            "{probe}"
        );
        // Stress components in VTK order: XY at 3, YZ at 4, XZ at 5.
        let stress = vtu_array(&xml, "stress");
        let t = crate::results::shown_all(crate::results::Quantity::Pressure, st.stress[k], &display);
        assert_eq!(&stress[6 * i..6 * i + 6], [t[0], t[1], t[2], t[3], t[5], t[4]].as_slice());
        assert_eq!(vtu_array(&xml, "has_result").iter().filter(|&&h| h == 1.0).count(), st.nodes.len());
        // Deterministic.
        s.execute("results.export.vtu", &json!({"step": "Load", "path": out})).unwrap();
        assert_eq!(std::fs::read_to_string(&out).unwrap(), xml);

        // Modes: one file per mode with its frequency, and a collection.
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let pvd = dir.join("modes.pvd").to_string_lossy().into_owned();
        let reply = s.execute("results.export.vtu", &json!({"step": "Modes", "path": pvd})).unwrap();
        let files = reply["files"].as_array().unwrap();
        assert_eq!(files.len(), 7, "six modes and the collection: {reply}");
        let mode2 = std::fs::read_to_string(dir.join("modes_0001.vtu")).unwrap();
        assert_eq!(vtu_array(&mode2, "mode"), [2.0]);
        let collection = std::fs::read_to_string(&pvd).unwrap();
        assert!(collection.contains("timestep=\"2.0\" part=\"0\" file=\"modes_0001.vtu\""), "{collection}");
        let one = dir.join("mode3.vtu").to_string_lossy().into_owned();
        s.execute("results.export.vtu", &json!({"step": "Modes", "path": one, "mode": 3, "encoding": "binary"})).unwrap();
        assert!(std::fs::read_to_string(&one).unwrap().contains("format=\"binary\""));

        // Refusals write nothing.
        let none = dir.join("none.vtu").to_string_lossy().into_owned();
        for (p, why) in [
            (json!({"step": "Modes", "path": none, "mode": 0}), "modes 1 to 6"),
            (json!({"step": "Modes", "path": none, "mode": 1_000_000_000}), "modes 1 to 6"),
            (json!({"step": "Load", "path": none, "mode": 1}), "frequency"),
            (json!({"step": "Load", "path": dir.join("x.vtk").to_string_lossy()}), ".vtu"),
            (json!({"step": "Load", "path": none, "frames": 3}), "frames"),
            (json!({"step": "Load", "path": none, "encoding": "hex"}), "encoding"),
            (json!({"step": "Nope", "path": none}), "has no result"),
        ] {
            let e = s.execute("results.export.vtu", &p).unwrap_err().to_string();
            assert!(e.contains(why), "{p}: {e}");
        }
        s.execute("mesh.node.add", &json!({"label": 9999, "xyz": [50, 50, 50]})).unwrap();
        let e = s.execute("results.export.vtu", &json!({"step": "Load", "path": none})).unwrap_err().to_string();
        assert!(e.contains("the model changed since step `Load` was solved"), "{e}");
        assert!(!dir.join("none.vtu").exists() && !dir.join("x.vtk").exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A buckling mode's eigenvalue is the dimensionless load factor: written as `load_factor`
    /// as it is, with no unit and no frequency; a frequency mode keeps `frequency` and `eigenvalue`.
    #[test]
    fn export_vtu_writes_a_buckling_mode_with_its_load_factor() {
        let dir = scratch("buckling");
        let out = dir.join("buckle.vtu").to_string_lossy().into_owned();
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "compress", "type": "force", "target": {"set": "tip"}, "vector": [-1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 2}, "boundary_conditions": ["clamp"], "loads": ["compress"]}},
        ]))
        .unwrap();
        let reply = s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
        let lambda = reply["modes"][0]["load_factor"].as_f64().unwrap();
        s.execute("results.export.vtu", &json!({"step": "Buckle", "path": out})).unwrap();
        let xml = std::fs::read_to_string(&out).unwrap();
        assert_eq!(vtu_array(&xml, "mode"), [1.0]);
        assert_eq!(vtu_array(&xml, "load_factor"), [lambda], "the load factor as the solve found it, in no unit");
        assert!(!xml.contains("eigenvalue") && !xml.contains("Name=\"frequency\""), "{}", &xml[..300]);
        let units = xml.lines().find(|l| l.contains("<!-- units:")).unwrap_or_default();
        assert!(!units.contains("load_factor"), "{units}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn export_vtu_writes_nonlinear_frames_and_heat() {
        let dir = scratch("nl-heat");
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.step.create", "params": {"name": "Large", "procedure": {"type": "nonlinear_static", "initial_increment": 0.25},
                "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Heater", "type": "temperature", "target": {"set": "root"}, "value": 100}},
            {"command": "model.set.create", "params": {"name": "skin", "faces": (1..=6).map(|f| json!({"element": 10, "face": f})).collect::<Vec<_>>()}},
            {"command": "model.load.create", "params": {"name": "Air", "type": "convection", "set": "skin", "film": 0.5, "sink": 20}},
            {"command": "model.step.create", "params": {"name": "Therm", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Heater"], "loads": ["Air"]}},
        ]))
        .unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Large"})).unwrap();
        s.execute("solve.heat", &json!({"step": "Therm"})).unwrap();

        let pvd = dir.join("large.pvd").to_string_lossy().into_owned();
        let reply = s.execute("results.export.vtu", &json!({"step": "Large", "path": pvd})).unwrap();
        let Kind::Static(st) = s.result("Large").unwrap().kind() else { panic!() };
        let h = st.nonlinear.as_ref().unwrap();
        assert_eq!(reply["files"].as_array().unwrap().len(), h.frames.len() + 1);
        let first = std::fs::read_to_string(dir.join("large_0000.vtu")).unwrap();
        let last = std::fs::read_to_string(dir.join(format!("large_{:04}.vtu", h.frames.len() - 1))).unwrap();
        assert!(first.contains("Name=\"displacement\"") && !first.contains("Name=\"reaction\""), "the final fields on the last frame only");
        // Each frame's own stress (#205): none unloaded, the frame's at an increment.
        assert!(vtu_array(&first, "von_mises").iter().all(|v| *v == 0.0));
        let second = std::fs::read_to_string(dir.join("large_0001.vtu")).unwrap();
        let largest = |xml: &str| vtu_array(xml, "von_mises").into_iter().fold(0.0, f64::max);
        assert!(largest(&second) > 0.0 && largest(&second) < largest(&last), "{} of {}", largest(&second), largest(&last));
        assert!(last.contains("Name=\"stress\"") && last.contains("Name=\"von_mises\""));
        assert_eq!(vtu_array(&last, "load_factor"), [h.frames.last().unwrap().load_factor]);
        assert!(!last.contains("plastic_strain"), "an elastic model has no plastic strain");

        let heat = dir.join("heat.vtu").to_string_lossy().into_owned();
        s.execute("results.export.vtu", &json!({"step": "Therm", "path": heat})).unwrap();
        let xml = std::fs::read_to_string(&heat).unwrap();
        let t = vtu_array(&xml, "temperature");
        assert!(t.contains(&100.0), "the heater's temperature");
        assert_eq!(vtu_array(&xml, "heat_flux").len(), 3 * s.model.nodes().len());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn export_vtu_writes_explicit_frames_as_a_series() {
        let dir = scratch("impact");
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "impact"})).unwrap();
        s.execute("solve.explicit", &json!({})).unwrap();
        let pvd = dir.join("impact.pvd").to_string_lossy().into_owned();
        let reply = s.execute("results.export.vtu", &json!({"path": pvd})).unwrap();
        let Kind::Explicit(e) = s.result("Impact").unwrap().kind() else { panic!() };
        let frames = e.frames.len();
        assert!(frames > 2);
        assert_eq!(reply["files"].as_array().unwrap().len(), frames + 1);
        let collection = std::fs::read_to_string(&pvd).unwrap();
        let times: Vec<f64> =
            collection.match_indices("timestep=\"").map(|(i, m)| collection[i + m.len()..].split('"').next().unwrap().parse().unwrap()).collect();
        assert_eq!(times.len(), frames);
        assert!(times.windows(2).all(|w| w[0] < w[1]), "{times:?}");
        let last = std::fs::read_to_string(dir.join(format!("impact_{:04}.vtu", frames - 1))).unwrap();
        let cell = &last[last.find("<CellData>").unwrap()..last.find("</CellData>").unwrap()];
        assert!(cell.contains("Name=\"stress\" NumberOfComponents=\"6\""), "{cell}");
        // A .vtu takes the last frame; `frames: "last"` makes a one-entry series.
        let one = dir.join("last.vtu").to_string_lossy().into_owned();
        s.execute("results.export.vtu", &json!({"path": one})).unwrap();
        assert_eq!(std::fs::read_to_string(&one).unwrap(), last);
        let lastp = dir.join("last.pvd").to_string_lossy().into_owned();
        assert_eq!(s.execute("results.export.vtu", &json!({"path": lastp, "frames": "last"})).unwrap()["files"].as_array().unwrap().len(), 2);
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn solved() -> Session {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        s
    }

    /// `range` clamps the legend (#191): kept with the field, cleared by "auto" or another
    /// field, reported in the reply; the true range is still there.
    /// A CSV reader (RFC 4180) for the tests: rows of fields, quotes undone.
    fn read_csv(text: &str) -> Vec<Vec<String>> {
        let (mut rows, mut row, mut field, mut quoted, mut chars) = (Vec::new(), Vec::new(), String::new(), false, text.chars().peekable());
        while let Some(c) = chars.next() {
            match (quoted, c) {
                (true, '"') if chars.peek() == Some(&'"') => {
                    chars.next();
                    field.push('"');
                }
                (true, '"') => quoted = false,
                (true, c) => field.push(c),
                (false, '"') => quoted = true,
                (false, ',') => row.push(std::mem::take(&mut field)),
                (false, '\r') => {}
                (false, '\n') => {
                    row.push(std::mem::take(&mut field));
                    rows.push(std::mem::take(&mut row));
                }
                (false, c) => field.push(c),
            }
        }
        rows
    }

    fn temp_csv(tag: &str) -> String {
        std::env::temp_dir().join(format!("fieldcraft-csv-{tag}-{}.csv", std::process::id())).to_string_lossy().into_owned()
    }

    /// `results.export.csv` writes what results.reactions and solve.probe reply, bit for bit
    /// after parsing; a set name with a comma and a quote round-trips (#92).
    #[test]
    fn results_export_as_csv() {
        let mut s = solved();
        let path = temp_csv("reactions");
        let sets = json!(["root", "tip"]);
        let reply = s.execute("results.export.csv", &json!({"what": "reactions", "path": path, "step": "Bend", "sets": sets})).unwrap();
        let sums = s.execute("results.reactions", &json!({"step": "Bend", "sets": sets})).unwrap();
        let rows = read_csv(&std::fs::read_to_string(&path).unwrap());
        assert_eq!(rows[0], ["set", "nodes", "fx [N]", "fy [N]", "fz [N]", "mx [N·mm]", "my [N·mm]", "mz [N·mm]"]);
        assert_eq!((reply["rows"].as_u64(), reply["step"].as_str()), (Some(4), Some("Bend")), "{reply}");
        // A name with a comma and a quote round-trips through a CSV reader.
        let named =
            Table { header: vec!["set".into(), "fx".into()], rows: vec![vec![Cell::Text("the \"root\", clamped".into()), Cell::Number(0.1)]] };
        assert_eq!(read_csv(&named.csv()), [vec!["set", "fx"], vec!["the \"root\", clamped", "0.1"]]);
        let total = rows.iter().find(|r| r[0] == "total").unwrap();
        assert_eq!(total[4].parse::<f64>().unwrap(), sums["total"]["force"][2].as_f64().unwrap(), "bit for bit");
        let applied = rows.iter().find(|r| r[0] == "applied").unwrap();
        assert_eq!((applied[1].as_str(), applied[5].as_str()), ("", ""), "the applied load has no nodes or moments");
        let path = temp_csv("probe");
        s.execute("results.export.csv", &json!({"what": "probe", "path": path, "step": "Bend", "nodes": [1, 2, 3]})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [1, 2, 3]})).unwrap();
        let rows = read_csv(&std::fs::read_to_string(&path).unwrap());
        assert_eq!(rows.len(), 4);
        let col = |name: &str| rows[0].iter().position(|h| h == name).unwrap_or_else(|| panic!("no {name}: {:?}", rows[0]));
        for (i, node) in probe["nodes"].as_array().unwrap().iter().enumerate() {
            assert_eq!(rows[i + 1][col("node")], node["node"].to_string());
            assert_eq!(rows[i + 1][col("uz [mm]")].parse::<f64>().unwrap(), node["displacement"][2].as_f64().unwrap());
            assert_eq!(rows[i + 1][col("s_yz [MPa]")].parse::<f64>().unwrap(), node["stress"][5].as_f64().unwrap());
            assert_eq!(rows[i + 1][col("von_mises [MPa]")].parse::<f64>().unwrap(), node["von_mises"].as_f64().unwrap());
        }
        assert!(!rows[0].iter().any(|h| h == "temperature"), "columns the step does not have are left out: {:?}", rows[0]);
        // A stale result is refused.
        // Every parameter the description names is taken: a set's nodes, points, a moment point.
        let set = s.execute("results.export.csv", &json!({"what": "probe", "path": path, "step": "Bend", "set": "tip"})).unwrap();
        assert!(set["rows"].as_u64().unwrap_or(0) > 0, "{set}");
        s.execute("results.export.csv", &json!({"what": "probe", "path": path, "step": "Bend", "at": [[0, 0, 0]]})).unwrap();
        s.execute("results.export.csv", &json!({"what": "reactions", "path": path, "step": "Bend", "about": [1, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 99_999, "xyz": [0, 0, 0]})).unwrap();
        assert!(s.execute("results.export.csv", &json!({"what": "reactions", "path": temp_csv("stale"), "step": "Bend"})).is_err());
        for p in ["reactions", "probe"] {
            let _ = std::fs::remove_file(temp_csv(p));
        }
    }

    #[test]
    fn a_path_plot_keeps_infinite_factors_of_safety() {
        let mut s = Session::default();
        let commands = json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[100,0,0],[100,10,0],[0,10,0],[0,0,10],[100,0,10],[100,10,10],[0,10,10]], "divisions": [2,1,1], "faces": {"6": "x0", "4": "x1", "3": "y0", "1": "z0"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]}},
            {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Bar", "face": "x1"}]}},
            {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]}},
            {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 235}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "symx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
            {"command": "model.boundary_condition.create", "params": {"name": "symy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
            {"command": "model.boundary_condition.create", "params": {"name": "symz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [100,5,5]}},
            {"command": "model.coupling.create", "params": {"name": "end", "reference_point": "RP", "set": "x1", "kind": "distributing", "dofs": [1,2,3]}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"reference_point": "RP"}, "vector": [1000,0,0]}},
            {"command": "model.step.create", "params": {"name": "Tension", "procedure": {"type": "static"}, "boundary_conditions": ["symx","symy","symz"], "loads": ["pull"]}},
            {"command": "solve.static", "params": {"step": "Tension"}},
            {"command": "model.step.create", "params": {"name": "Rest", "procedure": {"type": "static"}, "boundary_conditions": ["symx","symy","symz"], "loads": []}},
            {"command": "solve.static", "params": {"step": "Rest"}}
        ]);
        for command in commands.as_array().unwrap() {
            s.execute(command["command"].as_str().unwrap(), &command["params"]).unwrap();
        }
        let points = json!([[1, 5, 5], [99, 5, 5]]);
        // Uniform stress F/A = 10 MPa: the factor 235 / 10 all along.
        let loaded = s.execute("results.path", &json!({"step": "Tension", "field": "safety_factor", "points": points, "samples": 9})).unwrap();
        for v in loaded["values"].as_array().unwrap() {
            assert!((v.as_f64().unwrap() - 23.5).abs() < 1e-6, "{loaded}");
        }
        // Unloaded: no stress anywhere, an infinite factor at every station, not a gap.
        let dir = crate::tests::TempDir::new();
        let file = dir.path().join("path-safety.csv");
        let rest = s
            .execute(
                "results.path",
                &json!({"step": "Rest", "field": "safety_factor", "points": points, "samples": 9, "path": file.to_str().unwrap()}),
            )
            .unwrap();
        assert_eq!(rest["values"], json!(vec!["infinity"; 9]), "{rest}");
        assert!(rest["elements"].as_array().unwrap().iter().all(|e| e.is_u64()), "{rest}");
        let csv = std::fs::read_to_string(&file).unwrap();
        assert_eq!(csv.lines().skip(1).filter(|row| row.ends_with(",infinity")).count(), 9, "{csv}");
    }

    #[test]
    fn factor_of_safety_uniaxial_tension() {
        let mut s = Session::default();
        let commands = json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[100,0,0],[100,10,0],[0,10,0],[0,0,10],[100,0,10],[100,10,10],[0,10,10]], "divisions": [2,1,1], "faces": {"6": "x0", "4": "x1", "3": "y0", "1": "z0"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]}},
            {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Bar", "face": "x1"}]}},
            {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]}},
            {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 235}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "symx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
            {"command": "model.boundary_condition.create", "params": {"name": "symy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
            {"command": "model.boundary_condition.create", "params": {"name": "symz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [100,5,5]}},
            {"command": "model.coupling.create", "params": {"name": "end", "reference_point": "RP", "set": "x1", "kind": "distributing", "dofs": [1,2,3]}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"reference_point": "RP"}, "vector": [1000,0,0]}},
            {"command": "model.step.create", "params": {"name": "Tension", "procedure": {"type": "static"}, "boundary_conditions": ["symx","symy","symz"], "loads": ["pull"]}},
            {"command": "solve.static", "params": {"step": "Tension"}}
        ]);
        for command in commands.as_array().unwrap() {
            s.execute(command["command"].as_str().unwrap(), &command["params"]).unwrap();
        }
        // Uniform uniaxial stress F/A = 10 MPa, von Mises = 10 MPa, n = 235/10.
        let reply = s.execute("results.contour", &json!({"step": "Tension", "field": "safety_factor"})).unwrap();
        for end in ["min", "max"] {
            let factor = reply["contour"]["range"][end]["value"].as_f64().unwrap();
            assert!((factor - 23.5).abs() < 1e-6, "{reply}");
        }
        assert!(reply["contour"]["unit"].is_null());
        s.execute("model.material.strength", &json!({"name":"Steel", "yield": 250})).unwrap();
        assert!(s.execute("results.contour", &json!({"step": "Tension", "field": "safety_factor"})).is_err());
    }

    #[test]
    fn the_legend_range_can_be_clamped() {
        let mut s = solved();
        let r = s.execute("results.contour", &json!({"field": "von_mises", "range": {"max": 10}})).unwrap();
        let top = r["contour"]["range"]["max"]["value"].as_f64().unwrap();
        assert!(top > 10.0, "{r}");
        assert_eq!(r["contour"]["legend"], json!({"min": null, "max": 10.0}), "{r}");
        // The view keeps its range in SI: 10 MPa.
        let pa = |mpa: f64| fieldcraft_model::DisplaySystem::default().to_si(crate::results::Quantity::Pressure, mpa).unwrap();
        let v = s.results_view.clone().unwrap();
        let b = v.bands(0.0, pa(top));
        assert!(b.over && b.max == pa(10.0) && b.band(pa(top)) == Some(b.count));
        s.execute("results.contour", &json!({"field": "von_mises", "bands": 6})).unwrap();
        assert_eq!(s.results_view.as_ref().unwrap().range_max, Some(pa(10.0)), "kept with the field");
        s.execute("results.contour", &json!({"field": "von_mises", "range": {"max": "auto", "min": "2 MPa"}})).unwrap();
        assert_eq!(s.results_view.as_ref().map(|v| (v.range_min, v.range_max)), Some((Some(pa(2.0)), None)));
        s.execute("results.contour", &json!({"field": "displacement"})).unwrap();
        assert_eq!(s.results_view.as_ref().map(|v| (v.range_min, v.range_max)), Some((None, None)), "another field follows its own range");
        s.execute("results.contour", &json!({"field": "displacement", "range": {"max": 1e-3}})).unwrap();
        let r = s.execute("results.contour", &json!({"field": "displacement", "range": "auto"})).unwrap();
        assert!(r["contour"].get("legend").is_none(), "{r}");
    }

    /// On a solved finite-volume step every Results-tab command runs from its form, or is unavailable naming what the
    /// result lacks, or refuses naming the result; none asks for a solve. The contour form offers the step's own fields.
    #[test]
    fn every_results_command_fits_a_finite_volume_result() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let ids = [
            "results.deformed",
            "results.contour",
            "results.modes",
            "results.animate",
            "solve.probe",
            "results.reactions",
            "results.fluid.measure",
            "results.fluid.forces",
            "results.linearize",
            "results.difference",
            "results.xy",
            "results.path",
            "results.streamlines",
            "results.export.vtu",
            "results.openfoam",
        ];
        for id in ids {
            let spec = crate::find_command(id).unwrap();
            let message = match s.availability(spec) {
                Err(u) => u.to_string(),
                Ok(()) => {
                    let params = spec.form.map_or(json!({}), |f| crate::schema::prefill(f, &json!({})));
                    match s.execute(id, &params) {
                        Ok(_) => continue,
                        Err(e) => e.to_string(),
                    }
                }
            };
            assert!(!message.contains("Needs a solved") && !message.contains("Solve ›"), "{id}: {message}");
        }
        let (choices, start) = Field::form_choices(&s, Some("Flow")).unwrap();
        let result = s.latest_result("Flow").unwrap().0.clone();
        let mut available: Vec<&str> = Field::available(&result).map(Field::id).collect();
        available.push("none");
        assert_eq!(choices, available);
        assert_eq!(Some(start), s.results_view.as_ref().and_then(|v| v.contour).map(Field::id));
        let e = s.execute("results.contour", &json!({"step": "Flow", "field": "von_mises"})).unwrap_err().to_string();
        assert!(e.contains("a flow result has no stress fields"), "{e}");
    }

    /// results.view.save writes the shown vorticity range into its step as a multiple of U/D, undoably; a range that is
    /// not symmetric about zero is refused.
    #[test]
    fn results_view_save_writes_the_shown_vorticity_range_into_its_step() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let scale = {
            let r = s.latest_result("Flow").unwrap().0.clone();
            let crate::StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
            let reference = f.reference.as_ref().expect("the channel has walls to set the reference length");
            reference.speed / reference.length
        };
        let saved = |s: &crate::Session| match &s.model.step("Flow").unwrap().procedure {
            fieldcraft_model::Procedure::FluidFv(f) => f.vorticity_range,
            _ => None,
        };
        s.execute("results.contour", &json!({"field": "vorticity", "range": {"max": 3.0}})).unwrap();
        let reply = s.execute("results.view.save", &json!({})).unwrap();
        let written = saved(&s).expect("the range is saved");
        let shown = s.units().express(fieldcraft_model::units::Quantity::StrainRate, written * scale).unwrap();
        assert!((reply["bound"].as_f64().unwrap() - shown).abs() <= 1e-12 * shown.abs(), "{reply}");
        assert_eq!(s.result_steps().collect::<Vec<_>>(), vec![("Flow", true)], "a display setting leaves the result current");
        assert!((written - 3.0 / scale).abs() < 1e-12 * written.abs().max(1.0), "{written}");
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(saved(&s), None, "undo restores the automatic range");
        s.execute("results.contour", &json!({"field": "vorticity", "range": {"min": -1.0, "max": 3.0}})).unwrap();
        assert!(s.execute("results.view.save", &json!({})).is_err(), "an asymmetric range is refused");
        assert_eq!(saved(&s), None);
    }

    #[test]
    fn the_display_follows_the_commands_and_is_not_an_edit() {
        let mut s = solved();
        let (journal, revision) = (s.journal.len(), s.revision());
        // Solving showed the first solved step, a static one: contours on the undeformed shape.
        assert_eq!(s.results_view.as_ref().map(|v| (v.step.as_str(), v.contour, v.deformed)), Some(("Bend", Some(Field::VonMises), false)));
        s.execute("results.clear", &json!({})).unwrap();
        let r = s.execute("results.contour", &json!({"field": "von_mises"})).unwrap();
        assert_eq!(r["view"]["step"], "Bend", "{r}");
        assert_eq!(r["contour"]["field"], "von_mises");
        assert!(r["contour"]["range"]["max"]["value"].as_f64().unwrap() > 0.0, "{r}");
        let r = s.execute("results.deformed", &json!({"scale": 2.5})).unwrap();
        assert_eq!((r["view"]["deformed"].as_bool(), r["view"]["scale"].as_f64()), (Some(true), Some(2.5)));
        // Scale 0: the undeformed shape, still the deformed view (an animation's first picture).
        let r = s.execute("results.deformed", &json!({"scale": 0})).unwrap();
        assert_eq!((r["view"]["deformed"].as_bool(), r["view"]["scale"].as_f64()), (Some(true), Some(0.0)));
        s.execute("results.deformed", &json!({"scale": "auto", "show": false})).unwrap();
        assert_eq!(s.results_view.as_ref().map(|v| (v.deformed, v.scale)), Some((false, None)));
        // Modes switch to the frequency step (its own first look) and list the frequencies.
        let r = s.execute("results.modes", &json!({"mode": 3})).unwrap();
        assert_eq!((r["view"]["step"].as_str(), r["view"]["mode"].as_u64()), (Some("Modes"), Some(3)));
        assert_eq!(r["modes"].as_array().map(Vec::len), Some(4));
        assert_eq!(s.results_view.as_ref().map(|v| (v.contour, v.deformed)), Some((Some(Field::Displacement), true)), "a mode shape is deformed");
        assert!(s.execute("results.contour", &json!({"field": "von_mises"})).is_err());
        s.execute("results.contour", &json!({"field": "displacement", "bands": 6})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        // Changing the field keeps the deformation, its scale and the animation (#332).
        s.execute("results.deformed", &json!({"scale": 3})).unwrap();
        let r = s.execute("results.contour", &json!({"step": "Modes", "field": "displacement_z"})).unwrap();
        assert_eq!(
            (r["view"]["deformed"].as_bool(), r["view"]["scale"].as_f64(), r["view"]["animate"].as_bool()),
            (Some(true), Some(3.0), Some(true))
        );
        assert!(s.results_view.as_ref().is_some_and(|v| v.animate && v.bands == 6));
        s.execute("results.animate", &json!({"on": false})).unwrap();
        assert!(s.results_view.as_ref().is_some_and(|v| !v.animate));
        assert_eq!((s.journal.len(), s.revision()), (journal, revision), "display commands are not edits");
        // An edit makes the results stale; the display keeps showing them, marked.
        s.execute("model.material.edit", &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 2000, "poisson": 0}, "density": 1}))
            .unwrap();
        assert_eq!(s.results_report()["stale"], true);
        s.execute("results.clear", &json!({})).unwrap();
        assert!(s.results_view.is_none());
        assert!(s.execute("edit.undo", &json!({})).is_ok());
    }

    #[test]
    fn reactions_balance_the_load() {
        let mut s = solved();
        let r = s.execute("results.reactions", &json!({})).unwrap();
        // The clamp holds the whole downward tip force of 1 and its moment: about the origin the
        // tip force −1 z at x = 10 turns +10 about y, so the reactions turn −10.
        let root = &r["sets"][0];
        assert_eq!((root["set"].as_str(), root["nodes"].as_u64()), (Some("root"), Some(4)), "{r}");
        assert!((root["force"][2].as_f64().unwrap() - 1.0).abs() < 1e-9, "{r}");
        assert!((root["moment"][1].as_f64().unwrap() + 10.0).abs() < 1e-6, "{r}");
        assert!((r["total"]["force"][2].as_f64().unwrap() - 1.0).abs() < 1e-9);
        // About a point on the tip's line of action the moment about y vanishes; the tip set
        // has no reactions.
        let r = s.execute("results.reactions", &json!({"sets": ["root", "tip"], "about": [10, 0, 0]})).unwrap();
        assert!(r["sets"][0]["moment"][1].as_f64().unwrap().abs() < 1e-6, "{r}");
        assert_eq!(r["sets"][1]["force"][2].as_f64(), Some(0.0));
        let empty = s.execute("results.reactions", &json!({"sets": []})).unwrap();
        assert_eq!(empty["sets"][0]["set"], "root", "an empty list sums the step's boundary-condition sets: {empty}");
        assert!(s.execute("results.reactions", &json!({"step": "Modes"})).is_err());
        assert!(s.execute("results.reactions", &json!({"sets": ["nope"]})).is_err());
    }

    /// A beam 1000 long, clamped, with a force and a twist at its tip: the clamp carries the
    /// moments itself. Beams have no stress at their nodes, nor has a node only a spring reaches:
    /// no value, and not zero.
    #[test]
    fn a_beams_support_moments_are_summed_and_its_stress_is_no_value() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.node.add", "params": {"label": 9, "xyz": [0, 0, 900]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [2]}},
            {"command": "model.set.create", "params": {"name": "sprung", "nodes": [9]}},
            {"command": "model.spring.create", "params": {"name": "k", "type": "spring", "first": {"set": "sprung"}, "direction": {"dof": 1}, "stiffness": 400}},
            {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement", "target": {"set": "sprung"}, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.material.strength", "params": {"name": "Steel", "yield": 235}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 200, -500]}},
            {"command": "model.load.create", "params": {"name": "twist", "type": "moment", "target": {"set": "tip"}, "vector": [70000, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp", "guide"], "loads": ["push", "twist"]}}
        ]))
        .unwrap();
        let solved = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        assert!(solved["max_von_mises"].is_null(), "{solved}");
        let near = |v: &Value, want: [f64; 3]| (0..3).all(|k| (v[k].as_f64().unwrap() - want[k]).abs() < 1e-6 * 500_000.0);
        // About the origin −(r × F + M) of the loads; about the tip only the twist is left.
        for (about, want) in [([0, 0, 0], [-70_000.0, -500_000.0, -200_000.0]), ([1000, 0, 0], [-70_000.0, 0.0, 0.0])] {
            let r = s.execute("results.reactions", &json!({"step": "Bend", "about": about})).unwrap();
            assert!(near(&r["sets"][0]["moment"], want) && near(&r["total"]["moment"], want), "{r}");
        }
        assert_eq!(s.results_view.as_ref().and_then(|v| v.contour), Some(Field::Displacement), "the first look shows what there is");
        for field in ["von_mises", "max_principal", "stress_xx", "safety_factor"] {
            let e = s.execute("results.contour", &json!({"step": "Bend", "field": field})).unwrap_err().to_string();
            assert!(e.contains("beams have section forces"), "{field}: {e}");
        }
        let probe = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [1], "elements": [1]})).unwrap();
        let node = &probe["nodes"][0];
        assert!(node["von_mises"].is_null() && node["stress"].is_null() && node["reaction_moment"].is_array(), "{probe}");
        assert!(probe["elements"][0]["ends"].is_array(), "{probe}");
        assert_eq!(probe.get("max_von_mises"), Some(&Value::Null), "a peak that does not exist is said to be missing: {probe}");
        // A rod off the tip has a stress: the node they share shows it, the root still none.
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000, 0, 500]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "rod2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "rod", "elements": [2]}},
            {"command": "model.set.create", "params": {"name": "hook", "nodes": [3]}},
            {"command": "model.section.create", "params": {"name": "rod", "set": "rod", "material": "Steel", "kind": {"type": "rod", "area": 10}}},
            {"command": "model.boundary_condition.create", "params": {"name": "hang", "type": "displacement", "target": {"set": "hook"}, "values": [0, 0, 0, null, null, null]}},
            {"command": "model.step.activate", "params": {"step": "Bend", "boundary_conditions": ["hang"], "active": true}}
        ]))
        .unwrap();
        let solved = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        assert!(solved["max_von_mises"]["value"].as_f64().unwrap() > 1.0, "{solved}");
        // The largest stress is the rod's alone, and the solve says so, for as long as its result is kept.
        assert!(solved["warnings"].to_string().contains("1 beam element is not in the largest stress"), "{solved}");
        let Kind::Static(kept) = s.latest_result("Bend").unwrap().0.kind() else { panic!() };
        assert!(kept.warnings.iter().any(|w| w.contains("section forces")));
        let r = s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        assert!(r["contour"]["range"]["min"]["value"].as_f64().unwrap() > 1.0, "the root's missing stress is not a minimum of 0: {r}");
        // Beside the numbers it says that the beam's stress is not among them; a displacement is everybody's.
        assert_eq!(r["contour"]["left_out"], "1 beam is not included", "{r}");
        let moved = s.execute("results.contour", &json!({"step": "Bend", "field": "displacement"})).unwrap();
        assert!(moved["contour"].get("left_out").is_none(), "{moved}");
        s.execute("results.contour", &json!({"step": "Bend", "field": "von_mises"})).unwrap();
        // The rod divided since the solve: its stress at the node it shared with the beam stays.
        s.execute("mesh.member.subdivide", &json!({"element": 2, "divisions": 2})).unwrap();
        let (result, current) = s.latest_result("Bend").unwrap();
        let values = s.field_values(result, Field::VonMises, crate::results::Pick::default()).unwrap();
        let at = |label: u32| values[result.nodes().binary_search(&label).unwrap()];
        assert!(!current && at(1).is_nan() && at(9).is_nan() && at(2) > 1.0, "{values:?}");
    }

    /// A node only a spring reaches has no stress: not in a model of springs alone, and not in
    /// the saved increments of a nonlinear step beside a stressed part.
    #[test]
    fn a_node_only_a_spring_reaches_has_no_stress() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 90, "xyz": [0, 0, 90]}},
            {"command": "model.set.create", "params": {"name": "sprung", "nodes": [90]}},
            {"command": "model.spring.create", "params": {"name": "k", "type": "spring", "first": {"set": "sprung"}, "direction": {"dof": 1}, "stiffness": 400}},
            {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement", "target": {"set": "sprung"}, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"set": "sprung"}, "vector": [20, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Alone", "procedure": {"type": "static"}, "boundary_conditions": ["guide"], "loads": ["pull"]}}
        ]))
        .unwrap();
        let solved = s.execute("solve.static", &json!({"step": "Alone"})).unwrap();
        assert!(solved["max_von_mises"].is_null() && solved["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{solved}");
        let probe = s.execute("solve.probe", &json!({"step": "Alone", "nodes": [90]})).unwrap();
        assert!(probe["nodes"][0]["von_mises"].is_null() && probe.get("max_von_mises") == Some(&Value::Null), "{probe}");
        assert_eq!(s.results_view.as_ref().and_then(|v| v.contour), Some(Field::Displacement));
        assert!(s.execute("results.contour", &json!({"step": "Alone", "field": "von_mises"})).is_err());
        s.execute(
            "model.step.create",
            &json!({"name": "AloneNL", "procedure": {"type": "nonlinear_static"}, "boundary_conditions": ["guide"], "loads": ["pull"]}),
        )
        .unwrap();
        let solved = s.execute("solve.nonlinear", &json!({"step": "AloneNL"})).unwrap();
        assert!(solved["max_von_mises"].is_null() && solved["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{solved}");

        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[10,0,0],[10,10,0],[0,10,0],[0,0,20],[10,0,20],[10,10,20],[0,10,20]], "divisions": [1, 1, 2], "faces": {"1": "low", "2": "top"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "low", "geometry": [{"body": "Bar", "face": "low"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Bar", "face": "top"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "low"}}},
            {"command": "model.load.create", "params": {"name": "stretch", "type": "force", "target": {"set": "top"}, "vector": [0, 0, 500]}},
            {"command": "model.step.create", "params": {"name": "NL", "procedure": {"type": "nonlinear_static", "initial_increment": 0.5, "max_increment": 0.5}, "output": ["displacement", "stress"], "boundary_conditions": ["guide", "clamp"], "loads": ["pull", "stretch"]}}
        ]))
        .unwrap();
        s.execute("solve.nonlinear", &json!({"step": "NL"})).unwrap();
        let held = s.model.resolve_set("low").unwrap().nodes[0];
        for ask in [json!({"step": "NL", "nodes": [90, held], "frame": 1}), json!({"step": "NL", "nodes": [90, held]})] {
            let probe = s.execute("solve.probe", &ask).unwrap();
            let (sprung, bar) = (&probe["nodes"][0], &probe["nodes"][1]);
            assert!(sprung["stress"].is_null() && sprung["von_mises"].is_null() && sprung["displacement"].is_array(), "{probe}");
            assert!(bar["von_mises"].as_f64().unwrap() > 1.0 && probe["max_von_mises"]["node"] == json!(held), "{probe}");
        }
    }

    /// Springs and elastic connectors to the ground are supports: by statics a beam on two of them
    /// under a load P at a gives P b/L and P a/L, a bushing at a cantilever's root the load, its
    /// lever and its twist, and with them the total balances the loads. A spring between two
    /// nodes and a dashpot hold nothing.
    #[test]
    fn springs_to_the_ground_are_in_the_reaction_sums() {
        let near = |v: &Value, want: [f64; 3], size: f64| (0..3).all(|k| (v[k].as_f64().unwrap() - want[k]).abs() < 1e-9 * size);
        let beam = |rest: Value| {
            let mut script = json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [300, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000, 0, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
                {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2]}},
                {"command": "model.set.create", "params": {"name": "a", "nodes": [1]}},
                {"command": "model.set.create", "params": {"name": "p", "nodes": [2]}},
                {"command": "model.set.create", "params": {"name": "b", "nodes": [3]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}}}
            ]);
            script.as_array_mut().unwrap().extend(rest.as_array().unwrap().iter().cloned());
            let mut s = Session::default();
            s.run_script(&script).unwrap();
            let solved = s.execute("solve.static", &json!({})).unwrap();
            (s, solved)
        };
        // Held along by a support, up by two springs.
        let (mut s, solved) = beam(json!([
            {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement", "target": {"set": "a"}, "values": [0, 0, null, 0, null, 0]}},
            {"command": "model.spring.create", "params": {"name": "left", "type": "spring", "first": {"set": "a"}, "direction": {"dof": 3}, "stiffness": 150}},
            {"command": "model.spring.create", "params": {"name": "right", "type": "spring", "first": {"set": "b"}, "direction": {"dof": 3}, "stiffness": 90}},
            {"command": "model.spring.create", "params": {"name": "inner", "type": "spring", "first": {"set": "a"}, "second": {"set": "b"}, "direction": {"dof": 3}, "stiffness": 40}},
            {"command": "model.spring.create", "params": {"name": "damper", "type": "dashpot", "first": {"set": "b"}, "direction": {"dof": 3}, "coefficient": 5}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "p"}, "vector": [0, 0, -1000]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["guide"], "loads": ["push"]}}
        ]));
        // With the inner spring the shares follow the ends' own motion.
        let w = |s: &mut Session, n: u32| {
            s.execute("solve.probe", &json!({"step": "Load", "nodes": [n]})).unwrap()["nodes"][0]["displacement"][2].as_f64().unwrap()
        };
        let (wa, wb) = (w(&mut s, 1), w(&mut s, 3));
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        let ground = r["ground"].as_array().unwrap();
        assert_eq!(ground.iter().map(|g| g["name"].as_str().unwrap()).collect::<Vec<_>>(), ["left", "right"], "{r}");
        assert!(near(&ground[0]["force"], [0.0, 0.0, -150.0 * wa], 1000.0) && near(&ground[1]["force"], [0.0, 0.0, -90.0 * wb], 1000.0), "{r}");
        assert!(near(&r["total"]["force"], [0.0, 0.0, 1000.0], 1000.0), "{r}");
        assert!(near(&solved["ground_total"], [0.0, 0.0, 1000.0], 1000.0), "{solved}");
        s.run_script(&json!([
            {"command": "model.spring.delete", "params": {"name": "inner"}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        assert!(near(&r["ground"][0]["force"], [0.0, 0.0, 700.0], 1000.0) && near(&r["ground"][1]["force"], [0.0, 0.0, 300.0], 1000.0), "{r}");
        // About the origin: −x F_z, as the load's.
        assert!(near(&r["ground"][1]["moment"], [0.0, -300_000.0, 0.0], 1e6) && near(&r["total"]["moment"], [0.0, -300_000.0, 0.0], 1e6), "{r}");
        // Ten times as stiff since the solve, the springs would show ten times the force.
        s.execute("model.spring.edit", &json!({"name": "right", "type": "spring", "first": {"set": "b"}, "direction": {"dof": 3}, "stiffness": 900}))
            .unwrap();
        let e = s.execute("results.reactions", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(e.contains("solve the step again") && e.contains("spring `"), "{e}");
        s.execute("solve.static", &json!({})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        assert!(near(&r["ground"][1]["force"], [0.0, 0.0, 300.0], 1000.0), "{r}");

        // A bushing at the root alone: force, lever and twist.
        let (mut s, _) = beam(json!([
            {"command": "model.connector.create", "params": {"name": "mount", "kind": "bushing", "first": {"set": "a"}, "stiffness": [2000, 3000, 4000, 5e8, 6e8, 7e8]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "b"}, "vector": [70, 50, -1000]}},
            {"command": "model.load.create", "params": {"name": "twist", "type": "moment", "target": {"set": "b"}, "vector": [9000, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "loads": ["push", "twist"]}}
        ]));
        for (about, want) in [([0, 0, 0], [-9000.0, -1e6, -5e4]), ([1000, 0, 0], [-9000.0, 0.0, 0.0])] {
            let r = s.execute("results.reactions", &json!({"step": "Load", "about": about})).unwrap();
            assert_eq!((&r["ground"][0]["name"], &r["ground"][0]["kind"]), (&json!("mount"), &json!("connector")), "{r}");
            for row in [&r["ground"][0], &r["total"]] {
                assert!(near(&row["force"], [-70.0, -50.0, 1000.0], 1000.0) && near(&row["moment"], want, 1e6), "{r}");
            }
        }
        let path = std::env::temp_dir().join(format!("fieldcraft-ground-{}.csv", std::process::id()));
        s.execute("results.export.csv", &json!({"what": "reactions", "step": "Load", "path": path})).unwrap();
        let csv = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert!(csv.lines().any(|l| l.starts_with("mount,")), "{csv}");
    }

    /// A nonlinear step's increments: a bar on springs under a ramped load, whose springs carry
    /// the load factor's share at each.
    #[test]
    fn springs_to_the_ground_follow_a_nonlinear_steps_increments() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Post", "kind": "hex8", "corners": [[0,0,0],[10,0,0],[10,10,0],[0,10,0],[0,0,40],[10,0,40],[10,10,40],[0,10,40]], "divisions": [1, 1, 4], "faces": {"1": "low", "2": "top"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Post"}]}},
            {"command": "model.set.create", "params": {"name": "low", "geometry": [{"body": "Post", "face": "low"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Post", "face": "top"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "post", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.spring.create", "params": {"name": "bed", "type": "spring", "first": {"set": "low"}, "direction": {"dof": 3}, "stiffness": 500}},
            {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement", "target": {"set": "low"}, "values": [0, 0, null, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "top"}, "vector": [0, 0, -300]}},
            {"command": "model.step.create", "params": {"name": "NL", "procedure": {"type": "nonlinear_static", "initial_increment": 0.5, "max_increment": 0.5}, "boundary_conditions": ["guide"], "loads": ["push"]}}
        ]))
        .unwrap();
        s.execute("solve.nonlinear", &json!({"step": "NL"})).unwrap();
        for (frame, factor) in [(0, 0.0), (1, 0.5), (2, 1.0)] {
            let r = s.execute("results.reactions", &json!({"step": "NL", "frame": frame})).unwrap();
            let up = r["ground"][0]["force"][2].as_f64().unwrap();
            assert!((up - 300.0 * factor).abs() < 1e-4 && (r["total"]["force"][2].as_f64().unwrap() - up).abs() < 1e-4, "{r}");
        }
    }

    /// #2082: a cantilever whose tip is pushed far down carries nothing but its supports, so their
    /// moments add up to nothing about any point: taken where the nodes have gone, in every frame.
    /// Without nonlinear geometry they do on the undeformed model.
    #[test]
    fn reaction_moments_balance_on_the_deformed_model() {
        for large in [true, false] {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
                {"command": "mesh.block", "params": {"body": "B", "kind": "hex20", "corners": [[0, 0, 0], [100, 0, 0], [100, 10, 0], [0, 10, 0], [0, 0, 20], [100, 0, 20], [100, 10, 20], [0, 10, 20]], "divisions": [8, 1, 1], "faces": {"6": "root", "4": "tip"}}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
                {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "B", "face": "root"}]}},
                {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "B", "face": "tip"}]}},
                {"command": "model.material.create", "params": {"name": "S", "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "S", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "push", "type": "displacement", "target": {"set": "tip"}, "values": [null, null, -40, null, null, null]}},
                {"command": "model.step.create", "params": {"name": "Push", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": large, "initial_increment": 0.25}, "boundary_conditions": ["fix", "push"], "loads": []}},
                {"command": "solve.nonlinear", "params": {"step": "Push"}},
            ]))
            .unwrap();
            for p in [json!({"step": "Push"}), json!({"step": "Push", "about": [30, -7, 12]}), json!({"step": "Push", "frame": 1})] {
                let r = s.execute("results.reactions", &p).unwrap();
                let my = |v: &Value| v["moment"][1].as_f64().unwrap();
                let root = r["sets"].as_array().unwrap().iter().find(|x| x["set"] == "root").unwrap();
                assert!(my(root).abs() > 1e5, "{r}");
                assert!(my(&r["total"]).abs() < 1e-5 * my(root).abs(), "nonlinear geometry {large}: {r}");
            }
        }
    }

    /// #2083: the axial support of a ring carries its load and no bending moment; the radial sum is
    /// marked for what it is. With twist the ring's one moment is its torque.
    #[test]
    fn a_ring_has_no_moment_but_its_torque() {
        for twist in [false, true] {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
                {"command": "mesh.block", "params": {"body": "R", "kind": "quad8", "corners": [[10, 0, 0], [20, 0, 0], [20, 10, 0], [10, 10, 0]], "divisions": [2, 2], "edges": [{"corners": [1, 2], "name": "foot"}, {"corners": [3, 4], "name": "top"}]}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "R", "face": "area"}]}},
                {"command": "model.set.create", "params": {"name": "foot", "geometry": [{"body": "R", "edge": "foot"}]}},
                {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "R", "edge": "top"}]}},
                {"command": "model.material.create", "params": {"name": "S", "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "S", "kind": {"type": "axisymmetric", "twist": twist}}},
                {"command": "model.boundary_condition.create", "params": {"name": "hold", "type": "displacement", "target": {"set": "foot"}, "values": [null, 0, if twist { json!(0) } else { Value::Null }, null, null, null]}},
                {"command": "model.load.create", "params": {"name": "p", "type": "traction", "set": "top", "vector": [0, -10, if twist { 3 } else { 0 }]}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["hold"], "loads": ["p"]}},
                {"command": "solve.static", "params": {"step": "Load"}},
            ]))
            .unwrap();
            let r = s.execute("results.reactions", &json!({"step": "Load", "about": [5, 0, 0]})).unwrap();
            assert_eq!(r["axisymmetric"], true, "{r}");
            let total = &r["total"];
            let (force, moment) = (total["force"][1].as_f64().unwrap(), total["moment"].as_array().unwrap());
            let area = std::f64::consts::PI * 300.0;
            assert!((force - 10.0 * area).abs() < 1e-6 * force, "{r}");
            assert_eq!((moment[0].as_f64(), moment[2].as_f64()), (Some(0.0), Some(0.0)));
            // The hoop traction 3 on the top turns it by ∫ 3 r dA; along Z at x > 0 it turns
            // against Y, and its support holds that.
            let torque = if twist { 3.0 * 2.0 * std::f64::consts::PI * (20.0f64.powi(3) - 10.0f64.powi(3)) / 3.0 } else { 0.0 };
            assert!((moment[1].as_f64().unwrap() - torque).abs() < 1e-6 * force, "{r} {torque}");
        }
    }

    /// A block held through a reference point alone: the point's reaction has its own row and is
    /// in the total, which balances the load.
    #[test]
    fn a_support_at_a_reference_point_is_in_the_reaction_sums() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Post", "kind": "hex8", "corners": [[0,0,0],[10,0,0],[10,10,0],[0,10,0],[0,0,40],[10,0,40],[10,10,40],[0,10,40]], "divisions": [1, 1, 4], "faces": {"1": "low", "2": "top"}}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Post"}]}},
            {"command": "model.set.create", "params": {"name": "low", "geometry": [{"body": "Post", "face": "low"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Post", "face": "top"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "post", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.remote", "params": {"name": "Foot", "set": "low", "values": [0, 0, 0, 0, 0, 0]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "top"}, "vector": [100, 0, -300]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Foot"], "loads": ["push"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        let near = |v: &Value, want: [f64; 3]| (0..3).all(|k| (v[k].as_f64().unwrap() - want[k]).abs() < 1e-6);
        // The load acts at (5, 5, 40): r × F = (−1500, 5500, −500) about the origin.
        let foot = &r["reference_points"][0];
        assert_eq!(foot["name"], "Foot", "{r}");
        for row in [foot, &r["total"]] {
            assert!(near(&row["force"], [-100.0, 0.0, 300.0]) && near(&row["moment"], [1500.0, -5500.0, 500.0]), "{r}");
        }
        let path = std::env::temp_dir().join(format!("fieldcraft-reactions-{}.csv", std::process::id()));
        s.execute("results.export.csv", &json!({"what": "reactions", "step": "Load", "path": path})).unwrap();
        let csv = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert!(csv.lines().any(|l| l.starts_with("reference point Foot,")), "{csv}");
        // A point that only carries a load to the part has no reaction, and no row.
        s.run_script(&json!([
            {"command": "model.reference_point.create", "params": {"name": "Hook", "xyz": [5, 5, 50]}},
            {"command": "model.coupling.create", "params": {"name": "Grip", "reference_point": "Hook", "set": "top", "kind": "distributing"}},
            {"command": "model.load.create", "params": {"name": "lift", "type": "force", "target": {"reference_point": "Hook"}, "vector": [0, 0, 70]}},
            {"command": "model.step.activate", "params": {"step": "Load", "loads": ["lift"], "active": true}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        assert_eq!(r["reference_points"].as_array().map(Vec::len), Some(1), "{r}");
        assert!(near(&r["total"]["force"], [-100.0, 0.0, 230.0]), "{r}");
        // Switched off since the solve, the support is still in what was solved.
        s.execute("model.step.activate", &json!({"step": "Load", "boundary_conditions": ["Foot"], "active": false})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
        assert!(r["stale"] == true && r["reference_points"][0]["force"] == r["total"]["force"], "{r}");
        // Renamed since the solve, the point's reaction would be missing from the total.
        s.execute("model.rename", &json!({"kind": "reference_point", "from": "Foot", "to": "Base"})).unwrap();
        let e = s.execute("results.reactions", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(e.contains("`Foot`") && e.contains("solve the step again"), "{e}");
    }

    #[test]
    fn explicit_frames_drive_the_display() {
        let mut s = Session::default();
        s.run_script(&crate::sample::impact_mesh()).unwrap();
        s.execute("solve.explicit", &json!({})).unwrap();
        // The first look: the last frame, true scale, von Mises averaged from the elements.
        let r = s.results_report();
        assert_eq!((r["view"]["step"].as_str(), r["view"]["scale"].as_f64(), r["view"]["frame"].is_null()), (Some("Impact"), Some(1.0), true), "{r}");
        assert_eq!(r["frames"].as_array().map(Vec::len), Some(11));
        assert!(r["contour"]["range"]["max"]["value"].as_f64().unwrap() > 0.0, "{r}");
        // A frame by time: the nearest one.
        let r = s.execute("results.frame", &json!({"time": 1.3e-5})).unwrap();
        assert_eq!(r["view"]["frame"], 3, "{r}");
        assert!((r["time"].as_f64().unwrap() - 1.3e-5).abs() < 1e-6, "frames land on increments: {r}");
        // At frame 0 the bar has not hit yet: no stress.
        let r = s.execute("results.frame", &json!({"frame": 0})).unwrap();
        assert!(r["contour"]["range"]["max"]["value"].as_f64().unwrap().abs() < 1e-6, "{r}");
        s.execute("results.contour", &json!({"field": "displacement_x"})).unwrap();
        // Frames keep velocities: every node starts at 10 m/s.
        let r = s.execute("results.contour", &json!({"field": "velocity"})).unwrap();
        assert!((r["contour"]["range"]["min"]["value"].as_f64().unwrap() - 10000.0).abs() < 1e-6, "{r}");
        assert!(s.execute("results.frame", &json!({"frame": 11})).is_err());
        assert!(s.execute("results.modes", &json!({})).is_err());
        assert!(s.execute("results.reactions", &json!({})).is_err());
    }

    /// A session showing a synthetic fluid result ([`crate::flow::tests::channel`]).
    fn fluid() -> Session {
        // The synthetic result is in SI, and shown so.
        let mut s = Session { default_units: crate::units::si().clone(), ..Session::default() };
        s.store_result(crate::StepResult::Fluid(Box::new(crate::flow::tests::channel())));
        s
    }

    /// results.streamlines on a finite-volume step: the default seeds lie on the inflow face, every line runs to the
    /// outflow, the plot carries them over the nodes' box, and hostile counts are refused.
    #[test]
    fn fv_streamlines_run_from_the_inflow_to_the_outflow() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let r = s.latest_result("Flow").unwrap().0.clone();
        let reply = s.execute("results.streamlines", &json!({"step": "Flow", "count": 4})).unwrap();
        assert_eq!((reply["traced"]["seeds"].as_u64(), reply["traced"]["no_start"].as_u64()), (Some(4), Some(0)), "{reply}");
        let crate::StepResult::FluidFv(f) = r.as_ref() else { panic!("not a finite-volume result") };
        let bounds = crate::fv::flow::bounds(&s.model, f);
        let sl = StreamlineView { count: 4, ..StreamlineView::default() };
        let (_, lines) = s.traced.trace_fv(&s.model, &r, f.frames.len() - 1, &sl).unwrap();
        assert!(!lines.is_empty(), "{reply}");
        let length = bounds.max.x - bounds.min.x;
        for l in lines.iter() {
            let (first, last) = (l.points[0], *l.points.last().unwrap());
            // A seed sits inside the inflow face's first cell, a quarter of a cell from the face.
            assert!(first.x >= bounds.min.x && first.x - bounds.min.x < 0.1 * length, "{first:?}");
            // A line stops at its last point in the mesh: the midpoint sample past the outflow face ends it a step short.
            assert!(bounds.max.x - last.x >= 0.0 && bounds.max.x - last.x < 0.1 * length, "{last:?}");
        }
        let view = s.results_view.clone().unwrap();
        let plot = crate::flow::plot_fv(&s, &view, &r, &s.traced).unwrap();
        assert!(!plot.streamlines.is_empty());
        assert_eq!(plot.bounds(), bounds);
        // A cap of two steps cuts every line short: the reply counts them and warns.
        let capped = s.execute("results.streamlines", &json!({"step": "Flow", "count": 4, "max_steps": 2})).unwrap();
        assert_eq!(
            (capped["traced"]["stopped"]["step_cap"].as_u64(), capped["traced"]["warnings"].as_array().map(Vec::len)),
            (Some(4), Some(1)),
            "{capped}"
        );
        assert!(s.execute("results.streamlines", &json!({"step": "Flow", "count": 5000})).is_err());
        assert!(s.execute("results.streamlines", &json!({"step": "Flow", "count": 4, "max_steps": 0})).is_err());
    }

    /// A fluid step is shown with velocity on a slice across the flow, its obstacles coloured
    /// and streamlines from the inlet (#193); the commands change what is shown, not the model.
    #[test]
    fn fluid_steps_show_a_slice_the_obstacles_and_streamlines() {
        let mut s = fluid();
        let (journal, revision) = (s.journal.len(), s.revision());
        let r = s.results_report();
        assert_eq!(r["view"]["contour"], "velocity", "{r}");
        assert_eq!(r["contour"]["range"]["max"]["value"], 10.0, "{r}");
        assert_eq!(r["contour"]["range"]["max"]["at"], json!([9.5, 0.5, 0.5]), "{r}");
        assert_eq!(r["slice"], json!({"axis": "y", "position": 2.0}));
        assert_eq!((r["surface"].as_bool(), r["streamlines"]["inlet"].as_str()), (Some(true), Some("x_min")), "{r}");
        // A slice normal to z at 1.5 coloured by pressure; "auto" goes back to the middle, a new
        // axis starts there; positions outside the domain are refused; "none" hides it.
        let r = s.execute("results.slice", &json!({"axis": "z", "position": 1.5, "field": "pressure"})).unwrap();
        assert_eq!((r["slice"].clone(), r["contour"]["field"].as_str()), (json!({"axis": "z", "position": 1.5}), Some("pressure")), "{r}");
        assert_eq!(s.execute("results.slice", &json!({"position": "auto"})).unwrap()["slice"]["position"], 2.0);
        assert_eq!(s.execute("results.slice", &json!({"axis": "x"})).unwrap()["slice"], json!({"axis": "x", "position": 5.0}));
        let e = s.execute("results.slice", &json!({"position": 11})).unwrap_err().to_string();
        assert!(e.contains("0 to 10"), "{e}");
        assert!(s.execute("results.slice", &json!({"axis": "none"})).unwrap()["slice"].is_null());
        // results.contour reaches the same fields; nodal ones are refused.
        s.execute("results.contour", &json!({"field": "velocity", "bands": 6})).unwrap();
        assert!(s.execute("results.contour", &json!({"field": "von_mises"})).is_err());
        // Frames, by results.frame or with the slice.
        assert_eq!(s.execute("results.frame", &json!({"frame": 0})).unwrap()["time"], 0.0);
        assert_eq!(s.execute("results.slice", &json!({"frame": 1, "axis": "y"})).unwrap()["time"], 1.0);
        // Streamlines from the inlet, from seeds, along a line; hidden.
        let r = s.execute("results.streamlines", &json!({"count": 4})).unwrap();
        assert_eq!((r["traced"]["seeds"].as_u64(), r["traced"]["streamlines"].as_u64()), (Some(4), Some(4)), "{r}");
        // The reply's trace is the one the plot draws.
        let (view, result) = (s.results_view.as_ref().unwrap(), s.latest_result("Flow").unwrap().0);
        let p = crate::flow::plot(view, result, &s.traced).unwrap();
        let sl = view.flow.as_ref().and_then(|f| f.streamlines.as_ref()).unwrap();
        assert!(std::sync::Arc::ptr_eq(&p.streamlines, &s.traced.trace(result, 1, sl).unwrap().1));
        let r = s.execute("results.streamlines", &json!({"seeds": [[0.5, 0.5, 0.5], [5.5, 1.5, 1.5], [50, 0, 0]]})).unwrap();
        assert_eq!((r["traced"]["streamlines"].as_u64(), r["traced"]["no_start"].as_u64()), (Some(1), Some(2)), "{r}");
        assert_eq!(r["streamlines"]["seeds"], 3);
        // #590: the plot (and the results panel) counts the seeds used, not the default `count`.
        let (view, result) = (s.results_view.as_ref().unwrap(), s.latest_result("Flow").unwrap().0);
        assert_eq!(crate::flow::plot(view, result, &s.traced).unwrap().seeds, 3);
        let r =
            s.execute("results.streamlines", &json!({"line": {"from": [0.5, 0.5, 0.5], "to": [0.5, 3.5, 3.5]}, "count": 5, "max_steps": 3})).unwrap();
        assert_eq!((r["traced"]["seeds"].as_u64(), r["traced"]["points"].as_u64()), (Some(5), Some(20)), "{r}");
        assert!(s.execute("results.streamlines", &json!({"show": false})).unwrap()["streamlines"].is_null());
        assert_eq!(s.execute("results.surface", &json!({"show": false})).unwrap()["surface"], false);
        // A fluid step animates its frames (the start-up transient), not a deformation.
        let r = s.execute("results.animate", &json!({})).unwrap();
        assert_eq!((r["view"]["animate"].as_bool(), r["view"]["deformed"].as_bool()), (Some(true), Some(false)), "{r}");
        assert!(s.execute("results.animate", &json!({"on": false})).unwrap()["view"]["animate"] == json!(false));
        assert_eq!((s.journal.len(), s.revision()), (journal, revision), "display commands are not edits");
        // Structural steps have none of it.
        let mut t = solved();
        for id in ["results.slice", "results.surface", "results.streamlines"] {
            assert!(t.execute(id, &json!({})).is_err(), "{id}");
            assert!(t.execute(id, &json!({"step": "Bend"})).is_err(), "{id}");
        }
    }

    /// #1025: the traced points come back with the reply, in the display system.
    #[test]
    fn streamlines_return_their_points_on_request() {
        let mut s = fluid();
        let ask = json!({"seeds": [[0.5, 0.5, 0.5], [50, 0, 0]], "return_points": true});
        let r = s.execute("results.streamlines", &ask).unwrap();
        let lines = r["traced"]["lines"].as_array().unwrap();
        assert_eq!((lines.len(), r["traced"]["lines_omitted"].as_u64()), (1, Some(0)), "{r}");
        let (points, speed) = (lines[0]["points"].as_array().unwrap(), lines[0]["speed"].as_array().unwrap());
        assert_eq!((points.len() as u64, speed.len()), (r["traced"]["points"].as_u64().unwrap(), points.len()), "{r}");
        // The flow runs along x at 1 + the cell's index, from the seed to the far face.
        assert_eq!((points[0].clone(), speed[0].as_f64()), (json!([0.5, 0.5, 0.5]), Some(1.0)), "{r}");
        assert!(points.iter().all(|p| p[1] == 0.5 && p[2] == 0.5), "{r}");
        assert!(points.windows(2).all(|w| w[0][0].as_f64() < w[1][0].as_f64()), "{r}");
        assert_eq!(lines[0]["stop"], "boundary");
        // Without the option the reply stays short.
        assert!(s.execute("results.streamlines", &json!({"count": 4})).unwrap()["traced"].get("lines").is_none());
        assert!(s.execute("results.streamlines", &json!({"return_points": 3})).is_err());
        // In millimetres.
        let mut mm = Session::default();
        mm.store_result(crate::StepResult::Fluid(Box::new(crate::flow::tests::channel())));
        let r = mm.execute("results.streamlines", &json!({"seeds": [[500, 500, 500]], "return_points": true})).unwrap();
        let line = &r["traced"]["lines"][0];
        assert!((line["points"][0][0].as_f64().unwrap() - 500.0).abs() < 1e-9, "{r}");
        assert!((line["speed"][0].as_f64().unwrap() - 1000.0).abs() < 1e-9, "{r}");
        // Lines past the cap are left out whole.
        let long = fieldcraft_render::flow::Streamline { points: vec![Default::default(); 60_000], speed: vec![0.0; 60_000], ..Default::default() };
        let r = traced_report(&[long.clone(), long], 2, 4000, true);
        assert_eq!((r["lines"].as_array().unwrap().len(), r["lines_omitted"].as_u64()), (1, Some(1)));
        assert!(r["warnings"].to_string().contains("not listed"), "{}", r["warnings"]);
    }

    /// #1025: a lattice step is written as image data, one frame or a series.
    #[test]
    fn export_vtu_writes_a_fluid_step_as_image_data() {
        let dir = scratch("lattice");
        let mut r = crate::flow::tests::channel();
        r.frames[1].temperature = (0..r.grid.len()).map(|c| c as f32).collect();
        r.temperature_reference = 300.0;
        use fieldcraft_io::vtk::Encoding::{Ascii, Base64};
        let least = [(1, Ascii), (0, Base64), (1, Base64)].map(|(k, encoding)| lattice_bytes(&r.frames[k], r.grid.len(), encoding));
        assert!(least[1] < least[2], "only the second frame has temperatures: {least:?}");
        let mut s = Session { default_units: crate::units::si().clone(), ..Session::default() };
        s.store_result(crate::StepResult::Fluid(Box::new(r)));
        let at = |name: &str| dir.join(name).to_string_lossy().into_owned();
        let reply = s.execute("results.export.vtu", &json!({"path": at("flow.vti")})).unwrap();
        assert_eq!((reply["cells"].as_u64(), reply["points"].as_u64()), (Some(160), Some(11 * 5 * 5)), "{reply}");
        let text = std::fs::read_to_string(at("flow.vti")).unwrap();
        assert!(text.contains("WholeExtent=\"0 10 0 4 0 4\" Origin=\"0.0 0.0 0.0\" Spacing=\"1.0 1.0 1.0\""), "{text}");
        let values = |name: &str| -> Vec<f64> {
            let from = text.find(&format!("Name=\"{name}\"")).unwrap();
            let body = &text[from + text[from..].find('>').unwrap() + 1..];
            body[..body.find('<').unwrap()].split_whitespace().map(|v| v.parse().unwrap()).collect()
        };
        assert_eq!(values("velocity").len(), 480);
        assert_eq!(values("velocity")[..6], [1.0, 0.0, 0.0, 2.0, 0.0, 0.0], "x runs fastest");
        assert_eq!(values("pressure")[..2], [10.0, 9.0]);
        assert_eq!(values("solid").iter().sum::<f64>(), 8.0);
        assert_eq!(values("temperature")[..2], [300.0, 301.0]);
        // A series holds every frame, each with its time.
        let reply = s.execute("results.export.vtu", &json!({"path": at("flow.pvd"), "encoding": "binary"})).unwrap();
        assert_eq!(reply["files"].as_array().unwrap().len(), 3, "{reply}");
        let collection = std::fs::read_to_string(at("flow.pvd")).unwrap();
        assert!(collection.contains("timestep=\"0.0\" part=\"0\" file=\"flow_0000.vti\""), "{collection}");
        assert!(collection.contains("timestep=\"1.0\" part=\"0\" file=\"flow_0001.vti\""), "{collection}");
        // What a big series is refused by before it is built is never more than its files take.
        for (name, least) in ["flow.vti", "flow_0000.vti", "flow_0001.vti"].iter().zip(least) {
            let size = std::fs::metadata(at(name)).unwrap().len();
            assert!(least > 0 && least <= size, "{name}: {size} bytes, estimated {least}");
        }
        // A grid is not an unstructured file, nor a mesh image data.
        let e = s.execute("results.export.vtu", &json!({"path": at("flow.vtu")})).unwrap_err().to_string();
        assert!(e.contains(".vti"), "{e}");
        let e = solved().execute("results.export.vtu", &json!({"step": "Bend", "path": at("bend.vti")})).unwrap_err().to_string();
        assert!(e.contains(".vtu"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn temperature_views_require_thermal_frames_and_follow_the_selected_frame() {
        let mut r = crate::flow::tests::channel();
        r.frames[0].temperature = vec![20.0; r.grid.len()];
        r.frames[1].temperature = vec![70.0; r.grid.len()];
        // The synthetic result is in SI (70 K), and shown so.
        let mut s = Session { default_units: crate::units::si().clone(), ..Session::default() };
        s.store_result(crate::StepResult::Fluid(Box::new(r)));
        for command in ["results.slice", "results.surface", "results.streamlines", "results.contour"] {
            let report = s.execute(command, &json!({"field": "temperature"})).unwrap();
            assert_eq!(report["contour"]["field"], "temperature", "{command}: {report}");
            assert_eq!(report["contour"]["range"]["max"]["value"], 70.0);
        }
        let report = s.execute("results.frame", &json!({"frame": 0})).unwrap();
        assert_eq!(report["contour"]["range"]["max"]["value"], 20.0);
        assert!(Field::available(s.latest_result("Flow").unwrap().0).any(|f| f == Field::Temperature));
        let before = s.results_view.clone();
        for command in ["results.slice", "results.surface", "results.streamlines"] {
            for params in [json!({"field": "temperature", "frame": u64::MAX}), json!({"field": ["temperature"]})] {
                assert!(s.execute(command, &params).is_err());
                assert_eq!(s.results_view, before);
            }
        }
        let mut incomplete = crate::flow::tests::channel();
        incomplete.frames[0].temperature = vec![20.0; incomplete.grid.len()];
        incomplete.frames[1].temperature = vec![70.0; incomplete.grid.len().saturating_sub(1)];
        let incomplete = crate::StepResult::Fluid(Box::new(incomplete));
        assert!(!Field::available(&incomplete).any(|f| f == Field::Temperature));
        let mut cold = fluid();
        let before = cold.results_view.clone();
        for command in ["results.slice", "results.surface", "results.streamlines", "results.contour"] {
            let error = cold.execute(command, &json!({"field": "temperature"})).unwrap_err().to_string();
            assert!(error.contains("isothermal"), "{command}: {error}");
            assert_eq!(cold.results_view, before);
        }
        assert!(!Field::available(cold.latest_result("Flow").unwrap().0).any(|f| f == Field::Temperature));
    }

    #[test]
    fn fluid_display_hostile_params_never_panic() {
        let s = fluid();
        let point = json!([0.5, 0.5, 0.5]);
        let hostile = [
            json!(null),
            json!([]),
            json!({"step": 7}),
            json!({"step": "Nope"}),
            json!({"field": "nope"}),
            json!({"field": 3}),
            json!({"axis": "w"}),
            json!({"axis": 1}),
            json!({"axis": ""}),
            json!({"position": 1e308}),
            json!({"position": -1e308}),
            json!({"position": "middle"}),
            json!({"position": [1]}),
            json!({"axis": "z", "position": -0.001}),
            json!({"frame": -1}),
            json!({"frame": 2}),
            json!({"frame": 1e300}),
            json!({"frame": "last"}),
            json!({"show": "yes"}),
            json!({"count": 0}),
            json!({"count": 2001}),
            json!({"count": -5}),
            json!({"count": 1e300}),
            json!({"count": "many"}),
            json!({"max_steps": 0}),
            json!({"max_steps": 100_001}),
            json!({"max_steps": u64::MAX}),
            json!({"seeds": []}),
            json!({"seeds": [[1, 2]]}),
            json!({"seeds": [[1e300, 0, 0]]}),
            json!({"seeds": [[1, "x", 0]]}),
            json!({"seeds": "here"}),
            json!({"seeds": vec![point.clone(); 2001]}),
            json!({"seeds": [point], "line": {"from": [0, 0, 0], "to": [1, 1, 1]}}),
            json!({"line": {"from": [0, 0, 0]}}),
            json!({"line": 5}),
            json!({"line": {"from": [0, 0, 0], "to": [1e13, 0, 0]}}),
            json!({"count": 2000, "max_steps": 100_000}),
            json!({"seeds": vec![point; 2000], "max_steps": 100_000}),
        ];
        for id in
            ["results.slice", "results.surface", "results.streamlines", "results.frame", "results.contour", "results.deformed", "results.animate"]
        {
            for p in &hostile {
                let mut t = s.clone();
                let _ = t.execute(id, p);
                assert_eq!(t.model, s.model);
                // Whatever was accepted still draws.
                let _ = crate::view::scene(&t, &crate::view::Palette::LIGHT);
            }
        }
    }

    #[test]
    fn results_hostile_params_never_panic() {
        let s = solved();
        let hostile = [
            json!(null),
            json!([]),
            json!({"step": 7}),
            json!({"step": "Nope"}),
            json!({"step": "Bend", "field": "nope"}),
            json!({"field": 3, "bands": 1e300}),
            json!({"field": "von_mises", "bands": 0}),
            json!({"field": "von_mises", "bands": 25}),
            json!({"field": "von_mises", "range": {"max": "high"}}),
            json!({"field": "von_mises", "range": {"min": 5, "max": 5}}),
            json!({"field": "von_mises", "range": {"min": 1e308, "max": -1e308}}),
            json!({"field": "von_mises", "range": 7}),
            json!({"what": 7, "path": "x.csv"}),
            json!({"what": "probe"}),
            json!({"what": "probe", "path": "", "nodes": [1]}),
            json!({"what": "probe", "path": "/no/such/dir/x.csv", "nodes": [1]}),
            json!({"what": "probe", "path": "x.csv", "nodes": vec![1; 1_000_000]}),
            json!({"what": "reactions", "path": "x.csv", "step": "Modes"}),
            json!({"what": "reactions", "path": "x.csv", "step": "Nope"}),
            json!({"scale": -1}),
            json!({"scale": -0.0001}),
            json!({"scale": 1e300}),
            json!({"scale": "big"}),
            json!({"scale": f64::NAN}),
            json!({"show": "yes"}),
            json!({"mode": 0}),
            json!({"mode": 99}),
            json!({"mode": -1}),
            json!({"step": "Bend", "mode": 1}),
            json!({"on": 5}),
            json!({"sets": "root"}),
            json!({"sets": [1, 2]}),
            json!({"sets": vec!["root"; 2000]}),
            json!({"about": [1e308, 1e308, 1e308]}),
            json!({"about": "here"}),
            json!({"frame": -1}),
            json!({"frame": 1e300}),
            json!({"time": "late"}),
            json!({"time": 1e308}),
            json!({"step": "Bend", "frame": 0}),
        ];
        for id in ["results.deformed", "results.contour", "results.modes", "results.animate", "results.frame", "results.reactions", "results.clear"] {
            for p in &hostile {
                let mut t = s.clone();
                let _ = t.execute(id, p);
                assert_eq!(t.model, s.model);
            }
        }
        // Nothing solved: every command says so.
        let mut empty = Session::default();
        for id in ["results.deformed", "results.modes", "results.reactions", "results.animate"] {
            let e = empty.execute(id, &json!({"field": "displacement"})).unwrap_err().to_string();
            assert!(e.contains("solve"), "{id}: {e}");
        }
    }
}
