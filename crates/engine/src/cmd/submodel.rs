//! Solid-to-solid submodeling: `model.boundary_condition.submodel` interpolates a solved global
//! step's nodal displacements onto the cut boundary set of a finer local submodel, creating a
//! [`BoundaryCondition::Submodel`].
//!
//! Each node of the local cut boundary set is located in a solid element of the global mesh and
//! takes the element's isoparametric shape-function interpolation of the global nodal
//! displacements, `u(x) = Σ Nᵢ(ξ(x)) uᵢ` ([`fieldcraft_fem::transfer::Locator`]; A. de Boer,
//! A. H. van Zuijlen & H. Bijl, *Review of coupling methods for non-matching meshes*, Comput.
//! Methods Appl. Mech. Engrg. 196(8):1515–1525, 2007; O. C. Zienkiewicz, R. L. Taylor &
//! J. Z. Zhu, *The Finite Element Method*, 7th ed., 2013).
//!
//! Unlike [`crate::cmd::initial`], every node of the cut boundary must lie in the global solid
//! mesh (or within `tolerance` of its boundary, for curved-surface discretization gaps); any node
//! farther outside is refused with a named error so no cut boundary node is left unconstrained.
//!
//! The values are those of the global result at the time: a global model changed or solved again
//! afterwards needs the command again (`replace`). Without `file`, the global mesh is this model's
//! solid elements that share no mesh with the cut boundary, so a local body meshed inside the
//! global one never takes its own displacements.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::transfer::Locator;
use fieldcraft_io::roots::Access;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{BoundaryCondition, Dofs, Model, Target};
use fieldcraft_solver::StepResult as Implicit;
use serde_json::{Value, json};

use super::{file_param, name, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const SUBMODEL: CommandSpec = CommandSpec {
    id: "model.boundary_condition.submodel",
    label: "Submodel Boundary",
    params: r#"{"name": "Cut", "set": "cut_boundary", "step": "Global", "file": "global.fc", "frame": 3, "dofs": [1, 2, 3], "tolerance": 0.5, "replace": false} — interpolates step `step`'s nodal displacements (a static, coupled, or nonlinear static step; `frame` selects a nonlinear increment, or the final state when left out) from the global model in `file` (its saved results, solved from its current definition; when `file` is left out, this model's current result, on the solid bodies whose mesh is not connected to `set`) onto every node of `set` in this local model by the global solid elements' shape functions, creating a `Submodel` boundary condition driving translation `dofs` (subset of [1, 2, 3], default [1, 2, 3]). Nodes outside the global mesh by at most `tolerance` (a length; by default the circular-arc sagitta (h/2) tan(θ/4) ≈ h²/(8R) of the global mean element size at the default 22.5° curvature angle) take the closest boundary point; any node farther outside fails with a named error, as does a node on no solid element. The values are copied: map again after solving the global model again. Set `replace: true` to update an existing boundary condition of that name. Add the boundary condition to the local step (model.step.activate)"#,
    form: Some(super::forms::SUBMODEL),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh, Requirement::Set],
    run: submodel,
};

/// Default outside tolerance for a global source mesh of mean element size `h`: the circular-arc
/// sagitta `s = R (1 − cos(θ/2)) = (h / 2) tan(θ/4)` (to first order `h θ / 8 = h² / (8 R)`) of a
/// chord `h = 2 R sin(θ/2)` spanning FieldCraft's default mesher curvature angle
/// `θ = DEFAULT_CURVATURE_ANGLE` (22.5°, 16 segments per turn; P. J. Frey & P.-L. George,
/// *Mesh Generation*, 2nd ed., 2008).
fn default_tolerance(mean_size: f64) -> f64 {
    0.5 * libm::tan(fieldcraft_mesh::tet::DEFAULT_CURVATURE_ANGLE / 4.0) * mean_size
}

/// Target nodes located between two cancellation checks.
const CHECK_EVERY: usize = 4096;

fn submodel(s: &mut Session, p: &Value) -> Result<Value> {
    let bc_name = name(p)?.to_string();
    let set: String = req(p, "set")?;
    let step: String = req(p, "step")?;
    let frame: Option<usize> = opt(p, "frame")?;
    let tolerance: Option<f64> = opt(p, "tolerance")?;
    let replace: bool = opt::<bool>(p, "replace")?.unwrap_or(false);
    let dofs = parse_dofs(p)?;
    if let Some(t) = tolerance
        && !(t >= 0.0 && t.is_finite())
    {
        return Err(EngineError::invalid("tolerance", "must be a length of zero or more"));
    }
    if !replace && s.model.boundary_condition(&bc_name).is_some() {
        return Err(EngineError::invalid("name", format!("boundary condition `{bc_name}` already exists (pass `replace: true` to replace it)")));
    }

    let targets = s.model.resolve_set(&set).map_err(|e| EngineError::invalid("set", e.to_string()))?.nodes;
    if targets.is_empty() {
        return Err(EngineError::invalid("set", format!("set `{set}` has no nodes to drive")));
    }
    // A shell's or beam's rotations would stay free at the cut, and a 2D model has no third translation.
    let solid: BTreeSet<u32> = s.model.elements().values().filter(|e| e.kind.dimension() == 3).flat_map(|e| e.nodes.iter().copied()).collect();
    if let Some(label) = targets.iter().find(|n| !solid.contains(n)) {
        return Err(EngineError::invalid(
            "set",
            format!(
                "node {label} of set `{set}` is on no solid element: a submodel's cut boundary drives solid elements only (shells, beams and 2D elements are not supported yet)"
            ),
        ));
    }

    let warnings: Vec<String> = Vec::new();
    let (file_model, source_disp, source_label) = match opt::<String>(p, "file")? {
        Some(_) => {
            let path = super::file::absolute(&file_param(s, p, "file", Access::Read)?);
            let bytes = super::file::read_file(&path, fieldcraft_io::MAX_FILE_BYTES)?;
            let file = fieldcraft_io::read(&bytes).map_err(|e| EngineError::Params(format!("{path}: {e}")))?;
            let stored = file
                .results
                .iter()
                .find(|r| r.result.step() == step)
                .ok_or_else(|| EngineError::invalid("step", format!("`{path}` keeps no results of a step `{}`", short(&step))))?;
            if fieldcraft_io::results::definition_hash(&file.model, &step, &file.geometry) != Some(stored.definition) {
                return Err(EngineError::invalid(
                    "step",
                    format!("the results of step `{step}` in `{path}` were solved from another definition than its model's; solve it again and save"),
                ));
            }
            let fieldcraft_io::results::Solved::Implicit(result) = &stored.result else {
                return Err(not_implicit(&step));
            };
            (Some(file.model), displacements(result, frame)?, format!("{path}, step {step}"))
        }
        None => {
            let result = s.result(&step).ok_or_else(|| {
                if s.latest_result(&step).is_some() {
                    EngineError::invalid(
                        "step",
                        format!(
                            "the results of step `{}` were solved before the last model edit and may be stale; save the solved global model before remeshing locally, then pass `file`",
                            short(&step)
                        ),
                    )
                } else {
                    EngineError::invalid("step", format!("step `{}` has no result yet; solve it or pass `file`", short(&step)))
                }
            })?;
            result.on_mesh("model.boundary_condition.submodel")?;
            let StepResult::Implicit(result) = result.as_ref() else {
                return Err(not_implicit(&step));
            };
            (None, displacements(result, frame)?, format!("step {step}"))
        }
    };

    let source_model = file_model.as_ref().unwrap_or(&s.model);
    let source_label = match frame {
        Some(f) => format!("{source_label}, frame {f}"),
        None => source_label,
    };

    // In one session, the local body is no part of the global mesh.
    let local = if file_model.is_none() { attached_elements(&s.model, &targets) } else { BTreeSet::new() };
    let mut elements = Vec::new();
    let mut element_disp = Vec::new();
    for (_, e) in source_model.elements().iter().filter(|(label, e)| e.kind.dimension() == 3 && !local.contains(label)) {
        let xyz: Option<Vec<[f64; 3]>> = e.nodes.iter().map(|n| source_model.node(*n).map(|x| x.xyz)).collect();
        let at: Option<Vec<[f64; 3]>> = e.nodes.iter().map(|n| source_disp.get(n).copied()).collect();
        if let (Some(xyz), Some(at)) = (xyz, at) {
            elements.push((e.kind, xyz));
            element_disp.push(at);
        }
    }
    if elements.is_empty() && !local.is_empty() {
        return Err(EngineError::Params(format!(
            "set `{set}` is on the only solid mesh of this model: give the global model's `file`, or mesh the local model as a body of its own"
        )));
    }
    if elements.is_empty() {
        return Err(EngineError::invalid("step", "the global source has no solid elements with displacements to map from"));
    }

    let locator = Locator::new(elements).map_err(|e| EngineError::Params(format!("the global source mesh: {e}")))?;
    let tolerance = tolerance.unwrap_or_else(|| default_tolerance(locator.mean_size()));

    let (mut inside, mut nearby, mut unmapped, mut farthest, mut max_disp) = (0usize, 0usize, 0usize, 0.0f64, 0.0f64);
    let mut first_outside: Option<(u32, [f64; 3])> = None;
    let mut mapped = BTreeMap::new();

    for (i, &label) in targets.iter().enumerate() {
        if i % CHECK_EVERY == 0 {
            fieldcraft_model::progress::check()?;
        }
        let x = s
            .model
            .node(label)
            .map(|n| n.xyz)
            .ok_or_else(|| EngineError::invalid("set", format!("node {label} of set `{set}` is not in the mesh")))?;
        let Some(hit) = locator.locate(x, tolerance) else {
            unmapped += 1;
            if first_outside.is_none() {
                first_outside = Some((label, x));
            }
            continue;
        };
        if hit.distance > 0.0 {
            nearby += 1;
            farthest = farthest.max(hit.distance);
        } else {
            inside += 1;
        }
        let Some(at) = element_disp.get(hit.element) else { continue };
        let mut u = [0.0; 3];
        for (a, w) in at.iter().zip(&hit.weights) {
            for k in 0..3 {
                u[k] += w * a[k];
            }
        }
        if !u.iter().all(|c| c.is_finite()) {
            return Err(EngineError::Params(format!("interpolated displacement at node {label} is not finite")));
        }
        let mag = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        max_disp = max_disp.max(mag);
        mapped.insert(label, u);
    }

    if let Some((first_label, pos)) = first_outside {
        let shown = |v| crate::units::shown(s.units(), crate::units::si(), Quantity::Length, v);
        return Err(EngineError::Params(format!(
            "{unmapped} of the {} nodes in set `{set}` (first: node {first_label} at [{}, {}, {}]) lie outside the global source mesh beyond tolerance {}; are both models in the same position and units?",
            targets.len(),
            shown(pos[0]),
            shown(pos[1]),
            shown(pos[2]),
            shown(tolerance),
        )));
    }

    let bc = BoundaryCondition::Submodel { target: Target::Set(set.clone()), values: mapped, dofs, source: source_label.clone() };
    if replace && s.model.boundary_condition(&bc_name).is_some() {
        s.model.replace_boundary_condition(&bc_name, bc)?;
    } else {
        s.model.add_boundary_condition(&bc_name, bc)?;
    }

    let beside = if nearby > 0 { format!("; {nearby} just outside the global mesh") } else { String::new() };
    Ok(json!({
        "summary": format!("{} nodes of {set} driven from step {step}{beside}", targets.len()),
        "name": bc_name,
        "set": set,
        "source": source_label,
        "dofs": dofs.list(),
        "nodes": targets.len(),
        "inside": inside,
        "nearby": nearby,
        "max_distance": farthest,
        "tolerance": tolerance,
        "max_displacement": max_disp,
        "warnings": warnings,
    }))
}

/// The elements connected to `nodes` through shared nodes: the mesh the nodes are on.
fn attached_elements(model: &Model, nodes: &[u32]) -> BTreeSet<u32> {
    let mut by_node: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (&label, e) in model.elements() {
        for n in &e.nodes {
            by_node.entry(*n).or_default().push(label);
        }
    }
    let mut attached = BTreeSet::new();
    let mut queue = nodes.to_vec();
    // Each node's elements are taken once, so this ends.
    while let Some(n) = queue.pop() {
        for label in by_node.remove(&n).unwrap_or_default() {
            if attached.insert(label)
                && let Some(e) = model.element(label)
            {
                queue.extend(&e.nodes);
            }
        }
    }
    attached
}

fn parse_dofs(p: &Value) -> Result<Dofs> {
    let Some(raw) = p.get("dofs").filter(|v| !v.is_null()) else {
        return Dofs::try_from(vec![1, 2, 3]).map_err(EngineError::from);
    };
    let list: Vec<u8> =
        serde_json::from_value(raw.clone()).map_err(|_| EngineError::invalid("dofs", "must be a list of degrees of freedom from 1 to 3"))?;
    let dofs = Dofs::try_from(list).map_err(|e| EngineError::invalid("dofs", e.to_string()))?;
    if dofs.is_empty() || (dofs.bits() & !0b000_111) != 0 {
        return Err(EngineError::invalid("dofs", "must list one or more translation degrees of freedom from 1 to 3"));
    }
    Ok(dofs)
}

fn short(name: &str) -> String {
    name.chars().take(64).collect()
}

fn not_implicit(step: &str) -> EngineError {
    EngineError::Params(format!(
        "not supported yet: submodel mapping from an explicit or fluid step (`{}`); map from a static, coupled, or nonlinear static step",
        short(step)
    ))
}

fn displacements(r: &Implicit, frame: Option<usize>) -> Result<BTreeMap<u32, [f64; 3]>> {
    let wrong =
        |is: &str| EngineError::invalid("step", format!("step `{}` is {is}; submodel mapping reads a static step's displacements", short(r.step())));
    match r {
        Implicit::Static(st) => {
            let disp = match frame {
                Some(k) => {
                    let history = st.nonlinear.as_ref().ok_or_else(|| {
                        EngineError::invalid("frame", "linear static results have no stored frames; leave `frame` empty for the final state")
                    })?;
                    &history
                        .frames
                        .get(k)
                        .ok_or_else(|| {
                            EngineError::invalid(
                                "frame",
                                format!("step `{}` has frames 0 to {}", short(&st.step), history.frames.len().saturating_sub(1)),
                            )
                        })?
                        .displacement
                }
                None => &st.displacement,
            };
            if st.nodes.len() != disp.len() {
                return Err(EngineError::Params(format!("step `{}` has mismatched node and displacement counts", short(&st.step))));
            }
            Ok(st.nodes.iter().copied().zip(disp.iter().copied()).collect())
        }
        Implicit::Heat(_) => Err(wrong("a heat transfer step")),
        Implicit::Frequency(_) | Implicit::Buckling(_) => Err(wrong("a frequency or buckling step")),
        Implicit::Cavity(_) => Err(wrong("a cavity step")),
        Implicit::Driven(_) => Err(wrong("a driven step")),
        Implicit::Harmonic(_) => Err(wrong("a harmonic step")),
        Implicit::Magnetostatic(_) => Err(wrong("a magnetostatic step")),
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::BoundaryCondition;
    use serde_json::{Value, json};

    use crate::{Session, StepResult};

    fn scratch(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("fieldcraft-submodel-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// Build a filleted L-bracket in millimetres (`mm-t-s-N-MPa`) using four conforming `mesh.block`
    /// hex20 blocks with an R6 inside circular fillet at `(t, t)` (`t = 8`, `R = 6`, thickness `b = 10`).
    /// When `submodel` is `false`, `x_end = 50` (`"foot_end"`) and `z_end = 50` (`"leg_top"`).
    /// When `submodel` is `true`, the arms are cut at `x_end = 26` (`"cut_foot"`) and `z_end = 26` (`"cut_leg"`).
    fn build_filleted_bracket(s: &mut Session, n_diag: usize, n_arm: usize, n_y: usize, n_leg: usize, submodel: bool) {
        let t = 8.0_f64;
        let r = 6.0_f64;
        let b = 10.0_f64;
        let k = t + r; // 14.0
        let off = r / 2.0_f64.sqrt();
        let x_mid = k - off;
        let z_mid = k - off;
        let (x_end, z_end, foot_face, leg_face) = if submodel { (26.0, 26.0, "cut_foot", "cut_leg") } else { (50.0, 50.0, "foot_end", "leg_top") };

        let extrude = |xz: [[f64; 2]; 4]| -> [[f64; 3]; 8] {
            [
                [xz[0][0], 0.0, xz[0][1]],
                [xz[1][0], 0.0, xz[1][1]],
                [xz[2][0], 0.0, xz[2][1]],
                [xz[3][0], 0.0, xz[3][1]],
                [xz[0][0], b, xz[0][1]],
                [xz[1][0], b, xz[1][1]],
                [xz[2][0], b, xz[2][1]],
                [xz[3][0], b, xz[3][1]],
            ]
        };

        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {
                "command": "mesh.block",
                "params": {
                    "body": "Bracket",
                    "kind": "hex20",
                    "corners": extrude([[0.0, 0.0], [x_mid, z_mid], [k, t], [k, 0.0]]),
                    "divisions": [n_diag, n_arm, n_y],
                    "edges": [
                        {"corners": [2, 3], "arc": {"center": [k, 0.0, k]}},
                        {"corners": [6, 7], "arc": {"center": [k, b, k]}}
                    ],
                    "faces": {"4": "fillet"}
                }
            },
            {
                "command": "mesh.block",
                "params": {
                    "body": "Bracket",
                    "kind": "hex20",
                    "corners": extrude([[0.0, 0.0], [0.0, k], [t, k], [x_mid, z_mid]]),
                    "divisions": [n_arm, n_diag, n_y],
                    "edges": [
                        {"corners": [3, 4], "arc": {"center": [k, 0.0, k]}},
                        {"corners": [7, 8], "arc": {"center": [k, b, k]}}
                    ],
                    "faces": {"5": "fillet"}
                }
            },
            {
                "command": "mesh.block",
                "params": {
                    "body": "Bracket",
                    "kind": "hex20",
                    "corners": extrude([[k, 0.0], [k, t], [x_end, t], [x_end, 0.0]]),
                    "divisions": [n_diag, n_leg, n_y],
                    "faces": {"5": foot_face}
                }
            },
            {
                "command": "mesh.block",
                "params": {
                    "body": "Bracket",
                    "kind": "hex20",
                    "corners": extrude([[0.0, k], [0.0, z_end], [t, z_end], [t, k]]),
                    "divisions": [n_leg, n_diag, n_y],
                    "faces": {"4": leg_face}
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bracket"}]}},
            {"command": "model.set.create", "params": {"name": "fillet", "geometry": [{"body": "Bracket", "face": "fillet"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        ]))
        .unwrap();
    }

    fn max_fillet_von_mises(s: &Session, step: &str) -> f64 {
        let nodes = s.model.resolve_set("fillet").unwrap().nodes;
        let Some(StepResult::Implicit(fieldcraft_solver::StepResult::Static(st))) = s.result(step).map(|r| r.as_ref()) else {
            panic!("missing static result `{step}`");
        };
        nodes
            .iter()
            .map(|l| {
                let idx = st.nodes.binary_search(l).unwrap();
                st.von_mises[idx]
            })
            .fold(0.0_f64, f64::max)
    }

    /// Coarse global filleted L-bracket -> fine local submodel around the R6 fillet reproduces
    /// the full fine reference model's peak fillet von Mises stress within 2%.
    #[test]
    fn fillet_submodel_matches_full_fine_model_within_two_percent() {
        let dir = scratch("fillet");
        let global_path = dir.join("global.fc");
        let global_str = global_path.to_str().unwrap();

        // 1. Solve coarse global L-bracket (n_diag=2, n_arm=2, n_y=1, n_leg=6 -> 32 hex20 elements).
        let mut global = Session::default();
        build_filleted_bracket(&mut global, 2, 2, 1, 6, false);
        global
            .run_script(&json!([
                {"command": "model.set.create", "params": {"name": "foot", "geometry": [{"body": "Bracket", "face": "foot_end"}]}},
                {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Bracket", "face": "leg_top"}]}},
                {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "foot"}}},
                {"command": "model.load.create", "params": {"name": "Pull", "type": "traction", "set": "top", "vector": [5.0, 0.0, 0.0]}},
                {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}},
                {"command": "solve.static", "params": {"step": "Bend"}},
                {"command": "file.save", "params": {"path": global_str}},
            ]))
            .unwrap();

        // 2. Solve full fine reference L-bracket (n_diag=4, n_arm=6, n_y=2, n_leg=12 -> 288 hex20 elements).
        let mut full_fine = Session::default();
        build_filleted_bracket(&mut full_fine, 4, 6, 2, 12, false);
        full_fine
            .run_script(&json!([
                {"command": "model.set.create", "params": {"name": "foot", "geometry": [{"body": "Bracket", "face": "foot_end"}]}},
                {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Bracket", "face": "leg_top"}]}},
                {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "foot"}}},
                {"command": "model.load.create", "params": {"name": "Pull", "type": "traction", "set": "top", "vector": [5.0, 0.0, 0.0]}},
                {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}},
                {"command": "solve.static", "params": {"step": "Bend"}},
            ]))
            .unwrap();
        let ref_peak = max_fillet_von_mises(&full_fine, "Bend");

        // 3. Solve fine local submodel around the fillet (n_diag=4, n_arm=6, n_y=2, n_leg=4 -> 160 hex20 elements)
        // driven solely by the global coarse displacements on the two cut faces.
        let mut sub = Session::default();
        build_filleted_bracket(&mut sub, 4, 6, 2, 4, true);
        let reply = sub
            .run_script(&json!([
                {
                    "command": "model.set.create",
                    "params": {
                        "name": "cut",
                        "geometry": [
                            {"body": "Bracket", "face": "cut_foot"},
                            {"body": "Bracket", "face": "cut_leg"}
                        ]
                    }
                },
                {
                    "command": "model.boundary_condition.submodel",
                    "params": {"name": "DrivenCut", "set": "cut", "file": global_str, "step": "Bend"}
                },
                {"command": "model.step.create", "params": {"name": "Local", "procedure": {"type": "static"}, "boundary_conditions": ["DrivenCut"]}},
                {"command": "solve.static", "params": {"step": "Local"}},
            ]))
            .unwrap();
        let sub_peak = max_fillet_von_mises(&sub, "Local");
        let rel_err = (sub_peak - ref_peak).abs() / ref_peak;
        assert!(rel_err < 0.02, "submodel peak {sub_peak} vs full fine {ref_peak} (rel error {rel_err:.4}); reply: {:?}", reply[1]);
        assert!(reply[1]["nodes"].as_u64().unwrap() > 10);
        // The coarse global model alone is farther from the reference: the submodel is what helps.
        let coarse_err = (max_fillet_von_mises(&global, "Bend") - ref_peak).abs() / ref_peak;
        assert!(rel_err < coarse_err, "submodel {rel_err:.4} vs coarse global {coarse_err:.4}");

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Non-matching mesh patch test (Tet4 global -> Hex20 submodel), same-session submodeling,
    /// nonlinear frame selection, and `.fc` save/open round-trip.
    #[test]
    fn non_matching_patch_same_session_nonlinear_frame_and_file_round_trip() {
        let dir = scratch("patch");
        let global_path = dir.join("global_nl.fc");
        let sub_path = dir.join("sub.fc");

        // Global model: coarse Tet4 bar [0, 4] × [0, 1] × [0, 1] in m-kg-s-N-Pa, stretched in X.
        let mut global = Session::default();
        let corners_g =
            [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [4.0, 0.0, 1.0], [4.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
        global
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.block", "params": {"body": "Bar", "kind": "tet4", "corners": corners_g, "divisions": [2, 1, 1], "faces": faces}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
                {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Bar", "face": "f6"}]}},
                {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Bar", "face": "f4"}]}},
                {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "f3"}]}},
                {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "f1"}]}},
                {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "ux0", "type": "displacement", "target": {"set": "x0"}, "values": [0, null, null, null, null, null]}},
                {"command": "model.boundary_condition.create", "params": {"name": "uy0", "type": "displacement", "target": {"set": "y0"}, "values": [null, 0, null, null, null, null]}},
                {"command": "model.boundary_condition.create", "params": {"name": "uz0", "type": "displacement", "target": {"set": "z0"}, "values": [null, null, 0, null, null, null]}},
                {"command": "model.boundary_condition.create", "params": {"name": "pull", "type": "displacement", "target": {"set": "x1"}, "values": [0.004, null, null, null, null, null]}},
                {"command": "model.step.create", "params": {"name": "NL", "procedure": {"type": "nonlinear_static", "initial_increment": 0.5, "min_increment": 0.1, "max_increment": 0.5}, "boundary_conditions": ["ux0", "uy0", "uz0", "pull"]}},
                {"command": "solve.nonlinear", "params": {"step": "NL"}},
                {"command": "file.save", "params": {"path": global_path.to_str().unwrap()}},
            ]))
            .unwrap();

        // Fine Hex20 interior submodel [1, 3] × [0.2, 0.8] × [0.2, 0.8] driven on all 6 faces
        // at nonlinear frame 1 (load_factor = 0.5 -> ~100 MPa, vs ~200 MPa at the final frame).
        // Because `NL` is geometrically nonlinear while `SubStep` is linear static, boundary
        // contraction differs from small-strain elasticity by O(eps) (~0.02%), so we verify frame 1
        // within 0.05% (the linear static patch in one session below is exact to round-off).
        let mut sub = Session::default();
        let corners_s =
            [[1.0, 0.2, 0.2], [3.0, 0.2, 0.2], [3.0, 0.8, 0.2], [1.0, 0.8, 0.2], [1.0, 0.2, 0.8], [3.0, 0.2, 0.8], [3.0, 0.8, 0.8], [1.0, 0.8, 0.8]];
        let skin: Vec<Value> = (1..=6).map(|i| json!({"body": "Sub", "face": format!("f{i}")})).collect();
        sub.run_script(&json!([
            {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
            {"command": "mesh.block", "params": {"body": "Sub", "kind": "hex20", "corners": corners_s, "divisions": [3, 2, 2], "faces": faces}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Sub"}]}},
            {"command": "model.set.create", "params": {"name": "skin", "geometry": skin}},
            {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.submodel", "params": {"name": "Cut", "set": "skin", "file": global_path.to_str().unwrap(), "step": "NL", "frame": 1}},
            {"command": "model.step.create", "params": {"name": "SubStep", "procedure": {"type": "static"}, "boundary_conditions": ["Cut"]}},
            {"command": "solve.static", "params": {"step": "SubStep"}},
            {"command": "file.save", "params": {"path": sub_path.to_str().unwrap()}},
        ]))
        .unwrap();

        let Some(StepResult::Implicit(fieldcraft_solver::StepResult::Static(st))) = sub.result("SubStep").map(|r| r.as_ref()) else {
            panic!("static result");
        };
        for s in &st.stress {
            assert!((s[0] - 1.0e8).abs() < 5.0e4, "expected ~100 MPa at frame 1, got {s:?}");
            assert!(s[1..].iter().all(|c| c.abs() < 5.0e4), "transverse/shear should nearly vanish: {s:?}");
        }

        // Reopen saved `.fc` file and check the Submodel BC round-tripped cleanly.
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": sub_path.to_str().unwrap()})).unwrap();
        assert!(matches!(reopened.model.boundary_condition("Cut"), Some(BoundaryCondition::Submodel { .. })));
        reopened.execute("solve.static", &json!({"step": "SubStep"})).unwrap();

        // Without `file`: the global bar and the local block are two bodies of one model. The local
        // block is meshed first and held still in the global step, so taking its own displacements
        // (zero) in place of the bar's would show.
        let bodies = |names: &[&str]| names.iter().map(|b| json!({"body": b})).collect::<Vec<_>>();
        let set =
            |name: &str, face: &str| json!({"command": "model.set.create", "params": {"name": name, "geometry": [{"body": "G", "face": face}]}});
        let hold = |name: &str, on: &str, values: Value| json!({"command": "model.boundary_condition.create", "params": {"name": name, "type": "displacement", "target": {"set": on}, "values": values}});
        let skin: Vec<Value> = (1..=6).map(|i| json!({"body": "Sub", "face": format!("f{i}")})).collect();
        let mut same = Session::default();
        let r = same
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.block", "params": {"body": "Sub", "kind": "hex20", "corners": corners_s, "divisions": [3, 2, 2], "faces": faces}},
                {"command": "mesh.block", "params": {"body": "G", "kind": "hex8", "corners": corners_g, "divisions": [2, 1, 1], "faces": faces}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": bodies(&["G", "Sub"])}},
                {"command": "model.set.create", "params": {"name": "bar", "geometry": bodies(&["G"])}},
                {"command": "model.set.create", "params": {"name": "local", "geometry": bodies(&["Sub"])}},
                {"command": "model.set.create", "params": {"name": "skin", "geometry": skin}},
                set("x0", "f6"),
                set("y0", "f3"),
                set("z0", "f1"),
                set("x1", "f4"),
                {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
                hold("ux0", "x0", json!([0, null, null, null, null, null])),
                hold("uy0", "y0", json!([null, 0, null, null, null, null])),
                hold("uz0", "z0", json!([null, null, 0, null, null, null])),
                hold("pull", "x1", json!([0.004, null, null, null, null, null])),
                hold("park_local", "local", json!([0, 0, 0, null, null, null])),
                hold("park_bar", "bar", json!([0, 0, 0, null, null, null])),
                {"command": "model.step.create", "params": {"name": "GStep", "procedure": {"type": "static"}, "boundary_conditions": ["ux0", "uy0", "uz0", "pull", "park_local"]}},
                {"command": "solve.static", "params": {"step": "GStep"}},
                {"command": "model.boundary_condition.submodel", "params": {"name": "Cut", "set": "skin", "step": "GStep"}},
                {"command": "model.step.create", "params": {"name": "Local", "procedure": {"type": "static"}, "boundary_conditions": ["Cut", "park_bar"]}},
                {"command": "solve.static", "params": {"step": "Local"}},
            ]))
            .unwrap();
        let mapped = r.iter().find(|v| v["source"] == "step GStep").expect("the submodel command's reply");
        assert_eq!((&mapped["inside"], &mapped["nearby"]), (&mapped["nodes"], &json!(0)), "{mapped}");
        let Some(StepResult::Implicit(fieldcraft_solver::StepResult::Static(st))) = same.result("Local").map(|r| r.as_ref()) else {
            panic!("static result");
        };
        let local = same.model.resolve_set("local").unwrap().nodes;
        assert!(!local.is_empty());
        for n in local {
            let s = st.stress[st.nodes.binary_search(&n).unwrap()];
            assert!((s[0] - 2.0e8).abs() < 1.0 && s[1..].iter().all(|c| c.abs() < 1.0), "node {n}: {s:?}");
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Any cut-boundary node outside the global mesh beyond tolerance produces a named error
    /// and leaves the local model unchanged.
    #[test]
    fn outside_boundary_node_is_a_named_error() {
        let dir = scratch("outside");
        let global_path = dir.join("global.fc");
        let mut global = Session::default();
        let corners_g = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
        global
            .run_script(&json!([
                {"command": "mesh.block", "params": {"body": "G", "kind": "hex8", "corners": corners_g, "divisions": [2, 2, 2], "faces": faces}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "G"}]}},
                {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "G", "face": "f6"}]}},
                {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "root"}}},
                {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["fix"]}},
                {"command": "solve.static", "params": {"step": "Pull"}},
                {"command": "file.save", "params": {"path": global_path.to_str().unwrap()}},
            ]))
            .unwrap();

        let mut sub = Session::default();
        let corners_s = [
            [2.0, 2.0, 2.0],
            [15.0, 2.0, 2.0],
            [15.0, 8.0, 2.0],
            [2.0, 8.0, 2.0],
            [2.0, 2.0, 8.0],
            [15.0, 2.0, 8.0],
            [15.0, 8.0, 8.0],
            [2.0, 8.0, 8.0],
        ];
        sub.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "S", "kind": "hex8", "corners": corners_s, "divisions": [2, 1, 1], "faces": faces}},
            {"command": "model.set.create", "params": {"name": "cut_out", "geometry": [{"body": "S", "face": "f4"}]}},
        ]))
        .unwrap();

        let err = sub
            .execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "cut_out", "file": global_path.to_str().unwrap(), "step": "Pull"}),
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("cut_out") && err.contains("outside the global source mesh"), "{err}");
        assert!(sub.model.boundary_conditions().is_empty());

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Display units (`mm-t-s-N-MPa`) convert `tolerance` in and length outputs out.
    #[test]
    fn display_units_convert_parameters_and_reply() {
        let dir = scratch("units");
        let global_path = dir.join("global_mm.fc");
        let mut global = Session::default();
        let corners = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
        global
            .run_script(&json!([
                {"command": "mesh.block", "params": {"body": "G", "kind": "hex8", "corners": corners, "divisions": [2, 1, 1], "faces": faces}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "G"}]}},
                {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "G", "face": "f6"}]}},
                {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "G", "face": "f4"}]}},
                {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "x0"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "pull", "type": "displacement", "target": {"set": "x1"}, "values": [0.5, 0, 0, null, null, null]}},
                {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["fix", "pull"]}},
                {"command": "solve.static", "params": {"step": "Pull"}},
                {"command": "file.save", "params": {"path": global_path.to_str().unwrap()}},
            ]))
            .unwrap();

        let mut sub = Session::default();
        // Slightly past x = 10 by 0.2 mm: refused at tolerance 0.1 mm, accepted at tolerance 0.5 mm.
        let corners_s = [
            [2.0, 2.0, 2.0],
            [10.2, 2.0, 2.0],
            [10.2, 8.0, 2.0],
            [2.0, 8.0, 2.0],
            [2.0, 2.0, 8.0],
            [10.2, 2.0, 8.0],
            [10.2, 8.0, 8.0],
            [2.0, 8.0, 8.0],
        ];
        sub.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "S", "kind": "hex8", "corners": corners_s, "divisions": [1, 1, 1], "faces": faces}},
            {"command": "model.set.create", "params": {"name": "cut", "geometry": [{"body": "S", "face": "f4"}]}},
        ]))
        .unwrap();

        assert!(
            sub.execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "cut", "file": global_path.to_str().unwrap(), "step": "Pull", "tolerance": 0.1})
            )
            .is_err()
        );
        let reply = sub
            .execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "cut", "file": global_path.to_str().unwrap(), "step": "Pull", "tolerance": 0.5}),
            )
            .unwrap();
        assert!((reply["tolerance"].as_f64().unwrap() - 0.5).abs() < 1e-12, "{reply}");
        assert!((reply["max_distance"].as_f64().unwrap() - 0.2).abs() < 1e-9, "{reply}");
        assert!((reply["max_displacement"].as_f64().unwrap() - 0.5).abs() < 1e-9, "{reply}");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hostile_params_never_panic() {
        let dir = scratch("hostile");
        let missing_path = dir.join("missing.fc");
        let bad_path = dir.join("bad.fc");
        std::fs::write(&bad_path, b"not a fieldcraft archive").unwrap();
        let stale_path = dir.join("stale.fc");

        let mut s = Session::default();
        let corners = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "B", "kind": "hex8", "corners": corners, "divisions": [1, 1, 1], "faces": faces}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "B", "face": "f6"}]}},
            {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.step.create", "params": {"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["fix"]}},
            {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["fix"]}},
            {"command": "solve.static", "params": {"step": "Static"}},
            {"command": "solve.frequency", "params": {"step": "Modes"}},
        ]))
        .unwrap();

        // Save a file with stale results: solve Static, then edit material, then save.
        let mut stale = s.clone();
        stale
            .execute(
                "model.material.edit",
                &json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 190_000, "poisson": 0.3}, "density": 7.85e-9}),
            )
            .unwrap();
        stale.execute("file.save", &json!({"path": stale_path.to_str().unwrap()})).unwrap();

        // The same model as a global one, with current results.
        let good_path = dir.join("good.fc");
        s.execute("file.save", &json!({"path": good_path.to_str().unwrap()})).unwrap();

        for bad in [
            // The set is on the global mesh itself.
            json!({"name": "C", "set": "root", "step": "Static"}),
            json!({"name": "C", "set": "missing", "step": "Static"}),
            json!({"name": "C", "set": "", "step": "Static"}),
            json!({"name": "C", "set": 123, "step": "Static"}),
            json!({"name": "C", "set": "root", "step": "NoSuch"}),
            json!({"name": "C", "set": "root", "step": "Modes"}),
            json!({"name": "C", "set": "root", "step": "Static", "frame": 0}),
            json!({"name": "C", "set": "root", "step": "Static", "frame": -1}),
            json!({"name": "C", "set": "root", "step": "Static", "file": missing_path.to_str().unwrap()}),
            json!({"name": "C", "set": "root", "step": "Static", "file": bad_path.to_str().unwrap()}),
            json!({"name": "C", "set": "root", "step": "Static", "file": stale_path.to_str().unwrap()}),
            json!({"name": "C", "set": "root", "step": "Static", "tolerance": -1.0}),
            json!({"name": "C", "set": "root", "step": "Static", "tolerance": "x"}),
            json!({"name": "C", "set": "root", "step": "Static", "dofs": []}),
            json!({"name": "C", "set": "root", "step": "Static", "dofs": [1, 4]}),
            json!({"name": "C", "set": "root", "step": "Static", "dofs": [4]}),
            json!({"name": "fix", "set": "root", "step": "Static"}),
        ] {
            assert!(s.execute("model.boundary_condition.submodel", &bad).is_err(), "{bad}");
        }
        assert_eq!(s.model.boundary_conditions().len(), 1);

        // `replace: true` updates an existing Submodel BC cleanly.
        let params = json!({"name": "Sub", "set": "root", "step": "Static", "file": good_path.to_str().unwrap()});
        s.execute("model.boundary_condition.submodel", &params).unwrap();
        let mut again = params.clone();
        again["dofs"] = json!([1, 2]);
        assert!(s.execute("model.boundary_condition.submodel", &again).is_err(), "the name is taken");
        again["replace"] = json!(true);
        let r = s.execute("model.boundary_condition.submodel", &again).unwrap();
        assert_eq!(r["dofs"], json!([1, 2]));

        // Displacements typed by hand would be read in metres whatever the display units.
        let typed = json!({"name": "Sub", "type": "submodel", "target": {"set": "root"}, "values": [[1, [0.1, 0, 0]]]});
        for id in ["model.boundary_condition.create", "model.boundary_condition.edit"] {
            let e = s.execute(id, &typed).unwrap_err().to_string();
            assert!(e.contains("model.boundary_condition.submodel"), "{id}: {e}");
        }

        // A shell's edge: its rotations would stay free.
        for (label, xyz) in [(1001, [0, 0, 0]), (1002, [10, 0, 0]), (1003, [10, 10, 0]), (1004, [0, 10, 0])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1001, "kind": "quad4", "nodes": [1001, 1002, 1003, 1004]})).unwrap();
        s.execute("model.set.create", &json!({"name": "edge", "nodes": [1001, 1002]})).unwrap();
        let shell = json!({"name": "Shell", "set": "edge", "step": "Static", "file": good_path.to_str().unwrap()});
        let e = s.execute("model.boundary_condition.submodel", &shell).unwrap_err().to_string();
        assert!(e.contains("solid elements only"), "{e}");

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The default tolerance is the circular-arc sagitta `(h/2) tan(θ/4)` at FieldCraft's default
    /// 22.5° curvature angle: it covers a fine local mesh whose curved outer boundary sits on the
    /// exact circle past a 16-segment-per-turn linear global mesh, while refusing nodes clearly
    /// beyond that chord deviation.
    #[test]
    fn default_tolerance_matches_curvature_sagitta_and_covers_faceted_arc() {
        let dir = scratch("sagitta");
        let global_path = dir.join("ring_global.fc");
        let arc_block = |body: &str, r_out: f64, divisions: [usize; 3]| {
            json!({
                "command": "mesh.block",
                "params": {
                    "body": body,
                    "kind": "hex8",
                    "corners": [
                        [7.5, 0.0, 0.0],
                        [r_out, 0.0, 0.0],
                        [0.0, r_out, 0.0],
                        [0.0, 7.5, 0.0],
                        [7.5, 0.0, 1.0],
                        [r_out, 0.0, 1.0],
                        [0.0, r_out, 1.0],
                        [0.0, 7.5, 1.0],
                    ],
                    "divisions": divisions,
                    "edges": [
                        {"corners": [1, 4], "arc": {"center": [0.0, 0.0, 0.0]}},
                        {"corners": [2, 3], "arc": {"center": [0.0, 0.0, 0.0]}},
                        {"corners": [5, 8], "arc": {"center": [0.0, 0.0, 1.0]}},
                        {"corners": [6, 7], "arc": {"center": [0.0, 0.0, 1.0]}},
                    ],
                    "faces": {"1": "z0", "2": "z1", "3": "y0", "4": "outer", "5": "x0", "6": "inner"}
                }
            })
        };

        // Coarse global ring: 4 linear segments across 90° (exact 22.5° per chord).
        let mut global = Session::default();
        global
            .run_script(&json!([
                arc_block("Ring", 10.0, [1, 4, 1]),
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Ring"}]}},
                {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Ring", "face": "x0"}]}},
                {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Ring", "face": "y0"}]}},
                {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Ring", "face": "z0"}]}},
                {"command": "model.set.create", "params": {"name": "z1", "geometry": [{"body": "Ring", "face": "z1"}]}},
                {"command": "model.set.create", "params": {"name": "inner", "geometry": [{"body": "Ring", "face": "inner"}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
                {"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
                {"command": "model.boundary_condition.create", "params": {"name": "sz0", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
                {"command": "model.boundary_condition.create", "params": {"name": "sz1", "type": "symmetry", "target": {"set": "z1"}, "plane": "z"}},
                {"command": "model.load.create", "params": {"name": "p", "type": "pressure", "set": "inner", "magnitude": 100.0}},
                {"command": "model.step.create", "params": {"name": "Press", "procedure": {"type": "static"}, "boundary_conditions": ["sx", "sy", "sz0", "sz1"], "loads": ["p"]}},
                {"command": "solve.static", "params": {"step": "Press"}},
                {"command": "file.save", "params": {"path": global_path.to_str().unwrap()}},
            ]))
            .unwrap();

        // Fine local ring on the exact same circle R = 10: its mid-chord outer nodes protrude
        // outside the global chords by the exact sagitta R (1 − cos(π/16)).
        let mut fine = Session::default();
        fine.run_script(&json!([
            arc_block("Local", 10.0, [2, 16, 1]),
            {"command": "model.set.create", "params": {"name": "outer", "geometry": [{"body": "Local", "face": "outer"}]}},
        ]))
        .unwrap();
        let reply = fine
            .execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "outer", "file": global_path.to_str().unwrap(), "step": "Press"}),
            )
            .unwrap();
        let sagitta = 10.0 * (1.0 - libm::cos(std::f64::consts::PI / 16.0));
        let max_dist = reply["max_distance"].as_f64().unwrap();
        let used_tol = reply["tolerance"].as_f64().unwrap();
        assert!(reply["nearby"].as_u64().unwrap() > 0, "{reply}");
        assert!((max_dist - sagitta).abs() < 1e-6, "max_distance {max_dist} vs sagitta {sagitta}");
        assert!(used_tol > sagitta && used_tol < 1.1 * sagitta, "default tolerance {used_tol} vs sagitta {sagitta}");

        // A ring pushed 0.5 mm past R = 10 exceeds the sagitta tolerance (~0.20 mm) and is refused.
        let mut far = Session::default();
        far.run_script(&json!([
            arc_block("Local", 10.5, [1, 8, 1]),
            {"command": "model.set.create", "params": {"name": "outer", "geometry": [{"body": "Local", "face": "outer"}]}},
        ]))
        .unwrap();
        let err = far
            .execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "outer", "file": global_path.to_str().unwrap(), "step": "Press"}),
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("outside the global source mesh"), "{err}");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn same_session_local_remesh_refuses_stale_and_recovers_via_file_and_out_of_set_nonzero_does_not_drive() {
        let dir = scratch("remesh-recover");
        let global_path = dir.join("global-solved.fieldcraft");
        let mut s = Session::default();
        let corners = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let local_corners =
            [[2.0, 2.0, 2.0], [8.0, 2.0, 2.0], [8.0, 8.0, 2.0], [2.0, 8.0, 2.0], [2.0, 2.0, 8.0], [8.0, 2.0, 8.0], [8.0, 8.0, 8.0], [2.0, 8.0, 8.0]];
        let faces = json!({"1": "f1", "2": "f2", "3": "f3", "4": "f4", "5": "f5", "6": "f6"});
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "G", "kind": "hex8", "corners": corners, "divisions": [2, 1, 1], "faces": faces}},
            {"command": "mesh.block", "params": {"body": "L", "kind": "hex8", "corners": local_corners, "divisions": [1, 1, 1], "faces": faces}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "G"}, {"body": "L"}]}},
            {"command": "model.set.create", "params": {"name": "g_fix", "geometry": [{"body": "G", "face": "f6"}]}},
            {"command": "model.set.create", "params": {"name": "g_pull", "geometry": [{"body": "G", "face": "f4"}]}},
            {"command": "model.set.create", "params": {"name": "l_all", "geometry": [{"body": "L"}]}},
            {"command": "model.set.create", "params": {"name": "g_all", "geometry": [{"body": "G"}]}},
            {"command": "model.set.create", "params": {"name": "cut", "geometry": [{"body": "L", "face": "f6"}]}},
            {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 2e5, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "sec", "set": "all", "material": "Mat", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix_x", "type": "displacement", "target": {"set": "g_fix"}, "values": [0, 0, 0, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "pull_x", "type": "displacement", "target": {"set": "g_pull"}, "values": [0.1, null, null, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "park_l", "type": "fixed", "target": {"set": "l_all"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "park_g", "type": "fixed", "target": {"set": "g_all"}}},
            {"command": "model.step.create", "params": {"name": "GStep", "procedure": {"type": "static"}, "boundary_conditions": ["fix_x", "pull_x", "park_l"]}},
            {"command": "solve.static", "params": {"step": "GStep"}},
            {"command": "file.save_as", "params": {"path": global_path.to_str().unwrap()}},
            {"command": "model.boundary_condition.submodel", "params": {"name": "Cut", "set": "cut", "step": "GStep"}}
        ]))
        .unwrap();
        // Adding a node locally invalidates same-session `s.result("GStep")`: remapping without `file`
        // must be refused, and passing the saved solved global `file` with `replace: true` recovers.
        s.execute("mesh.node.add", &json!({"label": 99_999, "xyz": [2.0, 5.0, 5.0]})).unwrap();
        let err =
            s.execute("model.boundary_condition.submodel", &json!({"name": "Cut", "set": "cut", "step": "GStep", "replace": true})).unwrap_err();
        assert!(err.to_string().contains("save") && err.to_string().contains("file"), "{err}");
        let rep = s
            .execute(
                "model.boundary_condition.submodel",
                &json!({"name": "Cut", "set": "cut", "file": global_path.to_str().unwrap(), "step": "GStep", "replace": true}),
            )
            .unwrap();
        assert_eq!(rep["warnings"].as_array().unwrap().len(), 0, "{rep}");

        // Out-of-set nonzero Submodel values must not mark a step as driving motion.
        let mut m = fieldcraft_model::Model::default();
        m.set_node(1, [0.0; 3]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.add_set("cut", fieldcraft_model::Set { nodes: vec![1], ..Default::default() }).unwrap();
        m.add_boundary_condition(
            "Sub",
            fieldcraft_model::BoundaryCondition::Submodel {
                target: fieldcraft_model::Target::Set("cut".into()),
                values: [(1, [0.0; 3]), (2, [0.5, 0.0, 0.0])].into(),
                dofs: fieldcraft_model::Dofs::try_from(vec![1, 2, 3]).unwrap(),
                source: String::new(),
            },
        )
        .unwrap();
        let mut step = fieldcraft_model::Step::new("S", fieldcraft_model::Procedure::Static {});
        step.boundary_conditions.insert("Sub".into());
        m.add_step(step, None).unwrap();
        let diags = m.check();
        assert!(
            diags.iter().any(|d| d.message.contains("nothing loads the model")),
            "expected 'nothing loads the model' despite out-of-set nonzero value, got: {diags:?}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
