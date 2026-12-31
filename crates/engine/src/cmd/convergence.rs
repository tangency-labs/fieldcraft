//! `results.convergence`: mesh convergence study for a linear static step.
//!
//! Replays the session's journalled parametric meshing sequence across three or more mesh levels
//! on isolated session clones, solves the linear static step at each level, measures the actual
//! representative grid size `h` of each solved mesh (`(V/N)^(1/3)` in 3D, `(A/N)^(1/2)` in 2D,
//! `L/N` in 1D; Celik et al. 2008, Step 1), computes Richardson extrapolation and Roache's Grid
//! Convergence Index (GCI), and classifies whether the peak stabilizes or behaves as a stress
//! singularity.

use std::collections::BTreeSet;

use fieldcraft_fem::{Formulation, Solid, principal};
use fieldcraft_model::seeds::{Divisions, MAX_SEED_COUNT, Seed};
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{ContactSurfaces, Procedure, SizeControl, Target};
use fieldcraft_solver::{Limits, StaticResult, solve_static};
use serde_json::{Value, json};

use super::mesh::optional_count;
use super::opt;
use super::replace::MESHERS;
use super::solve::{limits, threads, with_threads};
use crate::convergence::{MAX_SIZES, MIN_REFINEMENT_RATIO, MIN_SIZES, Sample, analyze};
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Minimum number of refinement levels (3 grids required by Richardson extrapolation).
pub const MIN_LEVELS: usize = MIN_SIZES;
/// Maximum number of automatic refinement levels (work cap: `1.3^7 ≈ 6.3×` linear refinement).
pub const MAX_LEVELS: usize = 8;
/// Minimum grid refinement ratio `r = h_coarse / h_fine` (Celik et al., ASME J. Fluids Eng.
/// 130(7):078001, 2008, Step 2; ASME V&V 20-2009).
pub const MIN_RATIO: f64 = MIN_REFINEMENT_RATIO;
/// Maximum refinement ratio per level (work cap: `4^3 = 64×` 3D elements per level).
pub const MAX_RATIO: f64 = 4.0;
/// Default refinement ratio: above Celik et al. (2008)'s `1.3` minimum while keeping 3D
/// element growth practical (`1.5^3 = 3.375×` per level vs `8×` for grid doubling).
pub const DEFAULT_RATIO: f64 = 1.5;
/// Default permissible relative GCI discretization error (5%, following Zienkiewicz & Zhu,
/// IJNME 24(2):337–357, 1987; Zienkiewicz, Taylor & Zhu, 7th ed., 2013, ch. 15).
pub const DEFAULT_TOLERANCE: f64 = 0.05;

/// Minimum relative tolerance accepted on `tolerance`, matching the linear static solver's
/// equilibrium balance tolerance (`fieldcraft_solver::system::BALANCE_TOLERANCE`).
pub const MIN_TOLERANCE: f64 = 1e-6; // unit-factors: minimum convergence tolerance ratio
/// Maximum relative tolerance accepted on `tolerance` (50% uncertainty ceiling).
pub const MAX_TOLERANCE: f64 = 0.5;

pub const CONVERGENCE: CommandSpec = CommandSpec {
    id: "results.convergence",
    label: "Convergence",
    params: r#"{"step"?: "Load", "quantity"?: "von_mises" | "displacement" | "max_principal" | "stress_xx" | "stress_yy" | "stress_zz" | "stress_xy" | "stress_xz" | "stress_yz", "set"?: "fillet", "sizes"?: [4.0, 2.0, 1.0], "levels"?: 3, "ratio"?: 1.5, "tolerance"?: 0.05, "reference"?: 300.0, "max_dofs"?: 6000000, "max_factor_entries"?: 400000000, "threads"?: 8} — runs a mesh convergence study on a linear static step without modifying the open model: replays the session's journalled parametric meshing sequence on isolated copies across `sizes` (3 to 16 distinct lengths, coarsest to finest) or `levels` (3 to 8, default 3) refined by `ratio` (1.3 to 4, default 1.5) from the mesher's own size or block divisions (scaling local size controls and seeds proportionally), solves each mesh, measures the actual representative grid size `h` (`(V/N)^(1/3)` in 3D, `(A/N)^(1/2)` in 2D, `L/N` in 1D; Celik et al. 2008), and estimates the apparent order `p`, Richardson-extrapolated limit, discretization error and Roache's GCI (`F_s = 1.25`). Classifies the peak as `converged`, `converging`, `singular` (stress grows monotonically with non-decaying jumps `p <= 0` by at least `tolerance` while displacement converges), `oscillatory` or `not_converged`; with `reference`, also reports `reference_error`. Requires a journalled parametric mesher with an explicit `size` parameter (or `mesh.block` divisions with `levels`/`ratio`) and geometry-bound sets. A query: not journalled"#,
    form: Some(super::forms::RESULTS_CONVERGENCE),
    kind: CommandKind::Session,
    requires: &[Requirement::Step, Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::ActiveStep],
    run: run_convergence,
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum StudyQuantity {
    VonMises,
    Displacement,
    MaxPrincipal,
    StressXx,
    StressYy,
    StressZz,
    StressXy,
    StressXz,
    StressYz,
}

impl StudyQuantity {
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "von_mises" => Self::VonMises,
            "displacement" => Self::Displacement,
            "max_principal" => Self::MaxPrincipal,
            "stress_xx" => Self::StressXx,
            "stress_yy" => Self::StressYy,
            "stress_zz" => Self::StressZz,
            "stress_xy" => Self::StressXy,
            "stress_xz" => Self::StressXz,
            "stress_yz" => Self::StressYz,
            _ => return None,
        })
    }

    fn id(self) -> &'static str {
        match self {
            Self::VonMises => "von_mises",
            Self::Displacement => "displacement",
            Self::MaxPrincipal => "max_principal",
            Self::StressXx => "stress_xx",
            Self::StressYy => "stress_yy",
            Self::StressZz => "stress_zz",
            Self::StressXy => "stress_xy",
            Self::StressXz => "stress_xz",
            Self::StressYz => "stress_yz",
        }
    }

    fn is_stress(self) -> bool {
        self != Self::Displacement
    }

    fn unit_quantity(self) -> Quantity {
        if self == Self::Displacement { Quantity::Length } else { Quantity::Pressure }
    }

    fn value_at(self, r: &StaticResult, index: usize) -> f64 {
        match self {
            Self::VonMises => r.von_mises.get(index).copied().unwrap_or(0.0),
            Self::Displacement => r.displacement.get(index).copied().map(crate::results::magnitude).unwrap_or(0.0),
            Self::MaxPrincipal => r.stress.get(index).map(|s| principal(s)[0]).unwrap_or(0.0),
            Self::StressXx => r.stress.get(index).map_or(0.0, |s| s[0]),
            Self::StressYy => r.stress.get(index).map_or(0.0, |s| s[1]),
            Self::StressZz => r.stress.get(index).map_or(0.0, |s| s[2]),
            Self::StressXy => r.stress.get(index).map_or(0.0, |s| s[3]),
            Self::StressXz => r.stress.get(index).map_or(0.0, |s| s[4]),
            Self::StressYz => r.stress.get(index).map_or(0.0, |s| s[5]),
        }
    }

    fn prefers_abs(self) -> bool {
        matches!(self, Self::StressXx | Self::StressYy | Self::StressZz | Self::StressXy | Self::StressXz | Self::StressYz)
    }
}

/// One meshing command in the active meshing sequence.
#[derive(Clone)]
struct MeshStep {
    command: String,
    params: Value,
    bodies: Vec<String>,
    is_block: bool,
    is_mirror: bool,
    is_post: bool,
}

/// How the extracted meshing plan is parameterized.
#[derive(Clone, Copy)]
enum PlanSizing {
    /// Size-based mesher(s) with base size (SI m) read strictly from the mesher's own parameters.
    Sized(f64),
    /// Pure `mesh.block` plan parameterized by integer divisions rather than a target length.
    BlockDivisions,
}

/// Target scaling for one refinement trial.
#[derive(Clone, Copy)]
struct TrialTarget {
    factor: f64,
    requested_size: Option<f64>,
}

fn run_convergence(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let solve_limits = limits(s, p)?;
    let n_threads = threads(s, p)?;
    let step_name = select_linear_static_step(s, p)?;
    let quantity = match opt::<String>(p, "quantity")? {
        None => StudyQuantity::VonMises,
        Some(q) => StudyQuantity::parse(&q).ok_or_else(|| EngineError::param("quantity", ProblemKind::NotAChoice))?,
    };
    let set_name = opt::<String>(p, "set")?;
    if let Some(name) = set_name.as_deref() {
        validate_set(s, name)?;
    }
    let tolerance = match p.get("tolerance") {
        None => DEFAULT_TOLERANCE,
        Some(v) => v
            .as_f64()
            .filter(|x| x.is_finite() && (MIN_TOLERANCE..=MAX_TOLERANCE).contains(x))
            .ok_or_else(|| EngineError::param("tolerance", ProblemKind::NotInRange { min: MIN_TOLERANCE, max: MAX_TOLERANCE }))?,
    };
    let reference = match p.get("reference") {
        None | Some(Value::Null) => None,
        Some(v) => {
            let x = v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| EngineError::param("reference", ProblemKind::NotANumber))?;
            Some(x)
        }
    };

    let plan = extract_mesh_plan(s)?;
    validate_solve_sets(s, &step_name)?;
    let plan_sizing = extract_plan_sizing(s, &plan)?;
    let schedule = resolve_schedule(p, plan_sizing)?;

    let mut runs: Vec<RunOutcome> = Vec::with_capacity(schedule.len());
    let mut samples = Vec::with_capacity(schedule.len());
    let total_runs = schedule.len();

    for (idx, target) in schedule.iter().enumerate() {
        fieldcraft_model::progress::step(&format!("mesh {}/{total_runs}", idx + 1), idx + 1, total_runs);
        fieldcraft_model::progress::check()?;

        let run =
            run_single_mesh(s, &plan, target.factor, target.requested_size, &step_name, quantity, set_name.as_deref(), &solve_limits, n_threads)?;
        if let Some(prev) = runs.last()
            && run.grid_size >= prev.grid_size
        {
            let cur_h = crate::units::shown(s.units(), crate::units::si(), Quantity::Length, run.grid_size);
            let prev_h = crate::units::shown(s.units(), crate::units::si(), Quantity::Length, prev.grid_size);
            return Err(EngineError::Params(format!(
                "mesh {} did not produce a smaller representative grid size h than mesh {} ({cur_h} >= {prev_h}); use a larger refinement ratio or wider `sizes`",
                idx + 1,
                idx
            )));
        }
        samples.push(Sample { size: run.grid_size, value: run.value, displacement: run.model_max_displacement });
        runs.push(run);
    }

    let analysis = analyze(&samples, quantity.is_stress(), tolerance, reference)
        .ok_or_else(|| EngineError::Params("convergence analysis requires at least three valid mesh runs".into()))?;

    format_reply(s, &step_name, quantity, set_name.as_deref(), tolerance, reference, &runs, &analysis)
}

fn select_linear_static_step(s: &Session, p: &Value) -> Result<String> {
    if let Some(name) = opt::<String>(p, "step")? {
        let Some(st) = s.model.step(&name) else {
            return Err(EngineError::invalid("step", format!("no step `{name}`")));
        };
        if !matches!(st.procedure, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}) {
            return Err(EngineError::invalid("step", format!("step `{name}` is not a linear static step")));
        }
        return Ok(name);
    }
    if let Some(view) = &s.results_view
        && s.model.step(&view.step).is_some_and(|st| matches!(st.procedure, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}))
    {
        return Ok(view.step.clone());
    }
    for (name, _) in s.result_steps() {
        if s.model.step(name).is_some_and(|st| matches!(st.procedure, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {})) {
            return Ok(name.to_string());
        }
    }
    Ok(s.model
        .select_step(None, |proc| matches!(proc, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}), "linear static")?
        .name
        .clone())
}

fn validate_set(s: &Session, name: &str) -> Result<()> {
    let Some(set) = s.model.set(name) else {
        return Err(EngineError::invalid("set", format!("unknown set `{name}`")));
    };
    if set.geometry.is_empty() || !set.nodes.is_empty() || !set.elements.is_empty() || !set.faces.is_empty() {
        return Err(EngineError::invalid(
            "set",
            format!("set `{name}` selects mesh labels rather than pure geometry; create a geometry-only set so it survives remeshing"),
        ));
    }
    Ok(())
}

fn validate_solve_sets(s: &Session, step_name: &str) -> Result<()> {
    let Some(st) = s.model.step(step_name) else { return Ok(()) };
    for bc_name in &st.boundary_conditions {
        if let Some(bc) = s.model.boundary_condition(bc_name)
            && let Some(set_name) = bc.target().set()
        {
            validate_set(s, set_name)?;
        }
    }
    for load_name in &st.loads {
        if let Some(load) = s.model.load(load_name)
            && let Some(set_name) = load.set()
        {
            validate_set(s, set_name)?;
        }
    }
    for sec in s.model.sections().values() {
        if s.model.set(&sec.set).is_some() {
            validate_set(s, &sec.set)?;
        }
    }
    for coupling in s.model.couplings().values() {
        validate_set(s, &coupling.set)?;
    }
    for tie in s.model.ties().values() {
        validate_set(s, &tie.main)?;
        validate_set(s, &tie.secondary)?;
    }
    for bond in s.model.bonds().values() {
        validate_set(s, &bond.first)?;
        validate_set(s, &bond.second)?;
    }
    for contact in s.model.contacts().values() {
        match &contact.surfaces {
            ContactSurfaces::Pair { main, secondary } => {
                validate_set(s, main)?;
                validate_set(s, secondary)?;
            }
            ContactSurfaces::General { surface: Some(surf) } => validate_set(s, surf)?,
            ContactSurfaces::General { surface: None } => {}
        }
    }
    for cyc in s.model.cyclic_symmetries().values() {
        validate_set(s, &cyc.low)?;
        validate_set(s, &cyc.high)?;
    }
    for conn in s.model.connectors().values() {
        if let Some(set_name) = conn.first.set() {
            validate_set(s, set_name)?;
        }
        if let Some(set_name) = conn.second.as_ref().and_then(Target::set) {
            validate_set(s, set_name)?;
        }
    }
    for mass in s.model.masses().values() {
        if let Some(set_name) = mass.target.set() {
            validate_set(s, set_name)?;
        }
    }
    for spring in s.model.springs().values() {
        if let Some(set_name) = spring.first().set() {
            validate_set(s, set_name)?;
        }
        if let Some(set_name) = spring.second().and_then(Target::set) {
            validate_set(s, set_name)?;
        }
    }
    if !s.model.initial_fields().is_empty() {
        return Err(EngineError::invalid(
            "set",
            "initial fields assign values to node labels rather than geometry and cannot be mapped across remeshing",
        ));
    }
    Ok(())
}

/// Resolve the sequence of refinement trials (coarsest to finest).
fn resolve_schedule(p: &Value, sizing: PlanSizing) -> Result<Vec<TrialTarget>> {
    if let Some(v) = p.get("sizes") {
        let PlanSizing::Sized(base_size) = sizing else {
            return Err(EngineError::invalid("sizes", "mesh.block takes division counts rather than a mesh size; use `levels` and `ratio` instead"));
        };
        let arr = v
            .as_array()
            .filter(|a| (MIN_SIZES..=MAX_SIZES).contains(&a.len()))
            .ok_or_else(|| EngineError::invalid("sizes", format!("must be a list of {MIN_SIZES} to {MAX_SIZES} positive lengths")))?;
        let mut sizes = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let x = item
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| EngineError::invalid("sizes", format!("entry {i} must be a positive finite length")))?;
            sizes.push(x);
        }
        sizes.sort_by(|a, b| b.total_cmp(a));
        for w in sizes.windows(2) {
            if w[0] <= w[1] {
                return Err(EngineError::invalid("sizes", "mesh sizes must be strictly distinct"));
            }
        }
        return Ok(sizes.into_iter().map(|sz| TrialTarget { factor: sz / base_size, requested_size: Some(sz) }).collect());
    }

    let levels = optional_count(p, "levels", MIN_LEVELS as u64, MIN_LEVELS as u64..=MAX_LEVELS as u64)?;
    let ratio = match p.get("ratio") {
        None => DEFAULT_RATIO,
        Some(v) => v
            .as_f64()
            .filter(|x| x.is_finite() && (MIN_RATIO..=MAX_RATIO).contains(x))
            .ok_or_else(|| EngineError::param("ratio", ProblemKind::NotInRange { min: MIN_RATIO, max: MAX_RATIO }))?,
    };
    let mut out = Vec::with_capacity(levels);
    let mut factor = 1.0_f64;
    for _ in 0..levels {
        let requested_size = match sizing {
            PlanSizing::Sized(base) => Some(base * factor),
            PlanSizing::BlockDivisions => None,
        };
        out.push(TrialTarget { factor, requested_size });
        factor /= ratio;
    }
    Ok(out)
}

/// Extract the active parametric meshing pipeline strictly from `s.journal`.
/// Never guesses a mesher from element kinds or the open design.
fn is_readonly_or_config_mesh_cmd(cmd_id: &str) -> bool {
    matches!(
        cmd_id,
        "mesh.plan"
            | "mesh.plan.delete"
            | "mesh.seed.clear"
            | "mesh.seed.edge"
            | "mesh.seed.face"
            | "mesh.seed.list"
            | "mesh.size.clear"
            | "mesh.size.global"
            | "mesh.size.global.clear"
            | "mesh.size.growth"
            | "mesh.size.list"
            | "mesh.size.set"
            | "mesh.quality"
            | "mesh.quality.mark"
            | "mesh.check.duplicates"
            | "mesh.surface.check"
            | "mesh.verify"
            | "mesh.on_geometry"
            | "mesh.export.stl"
            | "mesh.export.vol"
            | "mesh.hex.detect"
            | "mesh.node.relax"
            | "mesh.node.relax.delete"
    )
}

fn plan_name_mutated_after(journal: &[(String, Value)], after_idx: usize, plan_name: &str) -> bool {
    for (cmd_id, params) in &journal[after_idx + 1..] {
        let mutated = match cmd_id.as_str() {
            "mesh.plan" => {
                params
                    .get("name")
                    .and_then(Value::as_str)
                    .map(str::to_owned)
                    .or_else(|| params.get("body").and_then(Value::as_str).map(fieldcraft_model::MeshPlan::default_name))
                    .as_deref()
                    == Some(plan_name)
            }
            "mesh.plan.delete" => params.get("name").and_then(Value::as_str) == Some(plan_name),
            "mesh.plan.apply" => params.get("plan").and_then(Value::as_object).is_some_and(|obj| {
                params
                    .get("name")
                    .and_then(Value::as_str)
                    .map(str::to_owned)
                    .or_else(|| obj.get("body").and_then(Value::as_str).map(fieldcraft_model::MeshPlan::default_name))
                    .as_deref()
                    == Some(plan_name)
            }),
            "model.rename" if params.get("kind").and_then(Value::as_str) == Some("mesh_plan") => {
                params.get("from").and_then(Value::as_str) == Some(plan_name) || params.get("to").and_then(Value::as_str) == Some(plan_name)
            }
            _ => false,
        };
        if mutated {
            return true;
        }
    }
    false
}

fn extract_mesh_plan(s: &Session) -> Result<Vec<MeshStep>> {
    let mut steps: Vec<MeshStep> = Vec::new();
    let mut active_sources: BTreeSet<String> = BTreeSet::new();
    let mut orphan_bodies: BTreeSet<String> = BTreeSet::new();
    let mut projected_bodies: BTreeSet<String> = BTreeSet::new();
    let mut unsupported_mesh_edits: BTreeSet<String> = BTreeSet::new();
    let mut edited_bodies: BTreeSet<String> = BTreeSet::new();

    let start = s
        .journal
        .iter()
        .rposition(|(cmd_id, params)| {
            cmd_id == "file.new" || cmd_id == "deck.read" || (cmd_id == "geometry.open" && params.get("model").and_then(Value::as_str) == Some("new"))
        })
        .map_or(0, |i| i + 1);
    let active_journal = &s.journal[start..];

    for (idx, (cmd_id, params)) in active_journal.iter().enumerate() {
        if cmd_id == "file.new" || cmd_id == "deck.read" || (cmd_id == "geometry.open" && params.get("model").and_then(Value::as_str) == Some("new"))
        {
            steps.clear();
            active_sources.clear();
            orphan_bodies.clear();
            projected_bodies.clear();
            unsupported_mesh_edits.clear();
            edited_bodies.clear();
            continue;
        }
        if cmd_id == "mesh.import.orphan" {
            steps.clear();
            active_sources.clear();
            projected_bodies.clear();
            unsupported_mesh_edits.clear();
            edited_bodies.clear();
            if let Some(body) = params.get("body").and_then(Value::as_str) {
                orphan_bodies.insert(body.to_string());
            } else {
                orphan_bodies.insert("*".to_string());
            }
            continue;
        }
        if cmd_id == "mesh.clear" {
            let cleared: Vec<String> = params
                .get("bodies")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(Value::as_str).map(str::to_string).collect())
                .unwrap_or_default();
            if cleared.is_empty() {
                // Cleared stale bodies: keep active steps for bodies still in the model/design.
                continue;
            }
            remove_bodies_from_plan(&mut steps, &cleared)?;
            for b in &cleared {
                active_sources.remove(b);
                orphan_bodies.remove(b);
                projected_bodies.remove(b);
                edited_bodies.remove(b);
            }
            if edited_bodies.is_empty() {
                unsupported_mesh_edits.clear();
            }
            continue;
        }
        if cmd_id == "mesh.block" {
            let body = params.get("body").and_then(Value::as_str).unwrap_or("Block").to_string();
            active_sources.insert(body.clone());
            orphan_bodies.remove(&body);
            projected_bodies.remove(&body);
            steps.push(MeshStep {
                command: cmd_id.clone(),
                params: params.clone(),
                bodies: vec![body],
                is_block: true,
                is_mirror: false,
                is_post: false,
            });
            continue;
        }
        if cmd_id == "mesh.hex.project" {
            let (_, targets_fn) =
                MESHERS.iter().find(|(id, _)| *id == cmd_id).ok_or_else(|| EngineError::Params("missing mesh.hex.project entry".into()))?;
            let bodies = mesher_targets(s, cmd_id, params, *targets_fn)?;
            remove_bodies_from_plan(&mut steps, &bodies)?;
            for b in bodies {
                active_sources.remove(&b);
                orphan_bodies.remove(&b);
                edited_bodies.remove(&b);
                projected_bodies.insert(b);
            }
            if edited_bodies.is_empty() {
                unsupported_mesh_edits.clear();
            }
            continue;
        }
        if let Some((_, targets_fn)) = MESHERS.iter().find(|(id, _)| *id == cmd_id) {
            let is_mirror = cmd_id == "mesh.mirror";
            let mut step_params = params.clone();
            if cmd_id == "mesh.plan.apply"
                && let Some(plan_name) = step_params.get("plan").and_then(Value::as_str)
                && (plan_name_mutated_after(active_journal, idx, plan_name) || s.model.mesh_plan(plan_name).is_none())
            {
                return Err(EngineError::Params(format!(
                    "named mesh plan `{plan_name}` was modified or deleted after it was applied; reapply it before running results.convergence"
                )));
            }
            if is_mirror && step_params.get("bodies").is_none_or(Value::is_null) {
                if active_sources.is_empty() {
                    return Err(EngineError::Params("mesh.mirror has no source bodies in the active meshing plan".into()));
                }
                if let Some(obj) = step_params.as_object_mut() {
                    obj.insert("bodies".into(), json!(active_sources.iter().cloned().collect::<Vec<_>>()));
                }
            }
            let bodies = mesher_targets(s, cmd_id, &step_params, *targets_fn)?;
            if !is_mirror {
                remove_bodies_from_plan(&mut steps, &bodies)?;
                for b in &bodies {
                    active_sources.insert(b.clone());
                    orphan_bodies.remove(b);
                    projected_bodies.remove(b);
                    edited_bodies.remove(b);
                }
                if edited_bodies.is_empty() {
                    unsupported_mesh_edits.clear();
                }
            } else {
                // Replace only an earlier mirror targeting the same image bodies.
                steps.retain(|st| !st.is_mirror || !st.bodies.iter().all(|b| bodies.contains(b)));
            }
            steps.push(MeshStep { command: cmd_id.clone(), params: step_params, bodies, is_block: false, is_mirror, is_post: false });
            continue;
        }
        if cmd_id == "mesh.tag" && !steps.is_empty() {
            let has_labels =
                ["nodes", "elements", "faces", "edges"].iter().any(|k| params.get(*k).and_then(Value::as_array).is_some_and(|a| !a.is_empty()));
            if has_labels {
                return Err(EngineError::Params(
                    "cannot replay label-based `mesh.tag` during results.convergence because node, element, face and edge labels change on remeshing; use geometry-based sets or tags instead"
                        .into(),
                ));
            }
        }
        if matches!(cmd_id.as_str(), "mesh.node.merge" | "mesh.node.relax.apply" | "mesh.tag" | "mesh.tag.clear") && !steps.is_empty() {
            steps.push(MeshStep {
                command: cmd_id.clone(),
                params: params.clone(),
                bodies: Vec::new(),
                is_block: false,
                is_mirror: false,
                is_post: true,
            });
            continue;
        }
        if cmd_id.starts_with("mesh.") && !is_readonly_or_config_mesh_cmd(cmd_id) {
            unsupported_mesh_edits.insert(cmd_id.clone());
            if active_sources.is_empty() {
                edited_bodies.insert("*".to_string());
            } else {
                edited_bodies.extend(active_sources.iter().cloned());
            }
        }
    }

    if !projected_bodies.is_empty() {
        return Err(EngineError::Params(
            "not supported yet: results.convergence cannot automatically rescale mesh.hex.project's explicit grid counts".into(),
        ));
    }

    let has_generator = steps.iter().any(|st| !st.is_mirror && !st.is_post);

    if !orphan_bodies.is_empty() {
        return Err(EngineError::Params(
            "the current mesh contains imported orphan bodies without parametric geometry; remesh them with mesh.tet.generate, mesh.hex.generate, mesh.planar, mesh.shell or mesh.block to run convergence"
                .into(),
        ));
    }

    if !has_generator {
        return Err(EngineError::Params(
            "the current mesh has no parametric meshing step to rerun; mesh with mesh.tet.generate, mesh.hex.generate, mesh.planar, mesh.shell or mesh.block first"
                .into(),
        ));
    }

    if !unsupported_mesh_edits.is_empty() {
        let list = unsupported_mesh_edits.into_iter().collect::<Vec<_>>().join(", ");
        return Err(EngineError::Params(format!(
            "cannot run results.convergence after unsupported mesh edit(s) ({list}) that cannot be replayed across refined meshes; remesh the affected bodies first"
        )));
    }

    Ok(steps)
}

fn accepts_bodies_list(cmd_id: &str) -> bool {
    matches!(
        cmd_id,
        "mesh.tet.generate" | "mesh.hex.generate" | "mesh.hex.sweep" | "mesh.hex.mapped" | "mesh.hex.octree" | "mesh.hex.blocks" | "mesh.cells"
    )
}

fn remove_bodies_from_plan(steps: &mut Vec<MeshStep>, replaced: &[String]) -> Result<()> {
    let mut error: Option<EngineError> = None;
    steps.retain_mut(|st| {
        if st.bodies.is_empty() || error.is_some() {
            return true;
        }
        let before = st.bodies.len();
        st.bodies.retain(|b| !replaced.contains(b));
        if st.bodies.is_empty() {
            return false;
        }
        if st.bodies.len() < before {
            let is_together =
                st.command == "mesh.tet.generate" && st.params.get("meshing").and_then(|m| m.get("type")).and_then(Value::as_str) == Some("together");
            if is_together {
                error = Some(EngineError::Params(
                    "cannot rerun `mesh.tet.generate` in `together` mode after part of its interface bodies was cleared; remesh the remaining bodies first"
                        .into(),
                ));
                return true;
            }
            if let Some(arr) = st.params.get_mut("bodies").and_then(Value::as_array_mut) {
                arr.retain(|v| v.as_str().is_some_and(|s| st.bodies.iter().any(|b| b == s)));
            } else if accepts_bodies_list(&st.command)
                && let Some(obj) = st.params.as_object_mut()
            {
                obj.remove("body");
                obj.insert("bodies".into(), json!(st.bodies.clone()));
            } else if st.command == "mesh.shell"
                && st.bodies.len() == 1
                && let Some(obj) = st.params.as_object_mut()
            {
                obj.insert("body".into(), json!(st.bodies[0].clone()));
            } else {
                error = Some(EngineError::Params(format!(
                    "cannot rerun `{}` for only the surviving bodies after part of its target bodies was cleared; remesh the remaining bodies explicitly",
                    st.command
                )));
            }
        }
        true
    });
    if let Some(err) = error { Err(err) } else { Ok(()) }
}

fn mesher_targets(s: &Session, cmd_id: &str, params: &Value, targets_fn: super::replace::Targets) -> Result<Vec<String>> {
    let converted = if let Some(form) = crate::find_command(cmd_id).and_then(|c| c.form) {
        let input = s.journal_reads(cmd_id);
        let target = match crate::units::frame(cmd_id) {
            crate::units::Frame::Si => crate::units::si(),
            crate::units::Frame::Geometry => crate::units::geometry(),
            crate::units::Frame::Input => input,
        };
        crate::units::convert_params(form, params, input, target)?
    } else {
        params.clone()
    };
    targets_fn(s, &converted)
}

/// Read the mesher's own size parameter (in SI metres) from `st.params`, without falling back
/// to model global size, automatic sizing, geometry diagonals or edge lengths.
fn step_explicit_size(s: &Session, st: &MeshStep) -> Option<f64> {
    if st.command == "mesh.plan.apply" {
        return match st.params.get("plan") {
            Some(Value::Object(plan_obj)) => {
                let v = plan_obj.get("size").filter(|v| !v.is_null())?;
                let si = crate::units::read(v, Quantity::Length, s.journal_reads(&st.command))?.ok()?;
                (si > 0.0 && si.is_finite()).then_some(si)
            }
            Some(Value::String(name)) => {
                let plan = s.model.mesh_plan(name)?;
                // `MeshPlan::size` is already stored in SI metres in `s.model`.
                (plan.size > 0.0 && plan.size.is_finite()).then_some(plan.size)
            }
            _ => None,
        };
    }
    let v = st.params.get("size").filter(|v| !v.is_null())?;
    let si = crate::units::read(v, Quantity::Length, s.journal_reads(&st.command))?.ok()?;
    (si > 0.0 && si.is_finite()).then_some(si)
}

/// Determine the plan's base sizing strictly from the journalled meshing steps' own parameters,
/// or refuse cleanly.
fn extract_plan_sizing(s: &Session, plan: &[MeshStep]) -> Result<PlanSizing> {
    let generators: Vec<&MeshStep> = plan.iter().filter(|st| !st.is_mirror && !st.is_post).collect();
    if generators.is_empty() {
        return Err(EngineError::Params(
            "the current mesh has no parametric meshing step to rerun; mesh with mesh.tet.generate, mesh.hex.generate, mesh.planar, mesh.shell or mesh.block first"
                .into(),
        ));
    }

    if generators.iter().all(|st| st.is_block) {
        for st in &generators {
            let valid_divs = st
                .params
                .get("divisions")
                .and_then(Value::as_array)
                .is_some_and(|a| !a.is_empty() && a.iter().all(|d| d.as_u64().is_some_and(|n| n >= 1)));
            if !valid_divs {
                return Err(EngineError::Params("cannot determine block divisions from `mesh.block`'s parameters".into()));
            }
        }
        return Ok(PlanSizing::BlockDivisions);
    }

    let mut base_size: Option<f64> = None;
    for st in &generators {
        if st.is_block {
            continue;
        }
        let Some(sz) = step_explicit_size(s, st) else {
            return Err(EngineError::Params(format!(
                "cannot determine a base mesh size from `{}`'s parameters; mesh with an explicit `size` first",
                st.command
            )));
        };
        if base_size.is_none() {
            base_size = Some(sz);
        }
    }

    base_size.map(PlanSizing::Sized).ok_or_else(|| {
        EngineError::Params("cannot determine a base mesh size from the meshing step's parameters; mesh with an explicit `size` first".into())
    })
}

/// Representative grid size `h` measured on the solved mesh per Celik et al. (2008) Step 1:
/// - 3D solids: `h = (V / N)^(1/3)` over all 3D elements (`Solid::volume`),
/// - 2D continua / shells: `h = (A / N)^(1/2)` over all 2D elements (`nodal::integrate_face`),
/// - 1D beams / rods: `h = L / N` over all 1D elements (`nodal::edge_points`).
///
/// When a mesh mixes topological dimensions, the highest dimension sets the domain measure so
/// incompatible physical units (volume, area, length) are never summed together.
fn representative_grid_size(model: &fieldcraft_model::Model) -> Result<f64> {
    let max_dim = model
        .elements()
        .values()
        .map(|e| e.kind.dimension())
        .max()
        .ok_or_else(|| EngineError::Params("solved mesh has no elements to measure grid size".into()))?;

    let mut total = 0.0_f64;
    let mut count = 0usize;
    let mut xyz: Vec<[f64; 3]> = Vec::with_capacity(20);

    for (&label, e) in model.elements() {
        if e.kind.dimension() != max_dim {
            continue;
        }
        xyz.clear();
        for &nid in &e.nodes {
            let node = model.node(nid).ok_or_else(|| EngineError::Params(format!("element {label} references missing node {nid}")))?;
            xyz.push(node.xyz);
        }
        let measure = match max_dim {
            3 => Solid::new(e.kind, &xyz, Formulation::Full)
                .and_then(|solid| solid.volume())
                .map_err(|err| EngineError::Params(format!("element {label}: {err}")))?,
            2 => element_area(&xyz).map_err(|err| EngineError::Params(format!("element {label}: {err}")))?,
            1 => element_length(&xyz).map_err(|err| EngineError::Params(format!("element {label}: {err}")))?,
            _ => return Err(EngineError::Params(format!("unsupported element dimension {max_dim}"))),
        };
        if !(measure > 0.0 && measure.is_finite()) {
            return Err(EngineError::Params(format!("element {label} has non-positive geometric measure ({measure})")));
        }
        total += measure;
        count += 1;
    }

    if count == 0 || !(total > 0.0 && total.is_finite()) {
        return Err(EngineError::Params("solved mesh has zero total geometric measure".into()));
    }

    let mean = total / (count as f64);
    let h = match max_dim {
        3 => libm::cbrt(mean),
        2 => mean.sqrt(),
        _ => mean,
    };
    if h > 0.0 && h.is_finite() { Ok(h) } else { Err(EngineError::Params("computed representative grid size is not finite".into())) }
}

fn element_area(xyz: &[[f64; 3]]) -> fieldcraft_model::Result<f64> {
    let mut area = 0.0;
    fieldcraft_model::nodal::integrate_face(xyz, |_n, nda| {
        area += (nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]).sqrt();
    })?;
    Ok(area)
}

fn element_length(xyz: &[[f64; 3]]) -> fieldcraft_model::Result<f64> {
    let points = fieldcraft_model::nodal::edge_points(xyz.len())?;
    let mut len = 0.0;
    for q in &points {
        let mut t = [0.0; 3];
        for (p, &dxi) in xyz.iter().zip(&q.dxi) {
            t[0] += dxi * p[0];
            t[1] += dxi * p[1];
            t[2] += dxi * p[2];
        }
        len += q.weight * (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    }
    Ok(len)
}

struct RunOutcome {
    grid_size: f64,
    requested_size: Option<f64>,
    nodes: usize,
    elements: usize,
    dofs: usize,
    equations: usize,
    factor_entries: usize,
    value: f64,
    peak_node: u32,
    peak_at: [f64; 3],
    model_max_displacement: f64,
    warnings: Vec<String>,
}

#[allow(clippy::too_many_arguments)]
fn run_single_mesh(
    base: &Session,
    plan: &[MeshStep],
    factor: f64,
    requested_size: Option<f64>,
    step_name: &str,
    quantity: StudyQuantity,
    set_name: Option<&str>,
    solve_limits: &Limits,
    n_threads: usize,
) -> Result<RunOutcome> {
    let mut trial = base.clone();
    trial.crash_journal = false;
    trial.solver_diagnostics = None;
    trial.usage = None;

    scale_model_sizing(&mut trial, factor)?;

    // Clear bodies built by `mesh.block` or created as `mesh.mirror` images so elements do not stack or block replay across trials.
    let reset_bodies: Vec<String> = plan.iter().filter(|st| st.is_block || st.is_mirror).flat_map(|st| st.bodies.iter().cloned()).collect();
    if !reset_bodies.is_empty() {
        super::replace::clear(&mut trial.model, reset_bodies.iter().map(String::as_str));
    }

    for st in plan {
        fieldcraft_model::progress::check()?;
        let params = scaled_step_params(base, &mut trial, st, factor)?;
        let input = base.journal_reads(&st.command).clone();
        trial.pinned_input = Some(input);
        trial.execute(&st.command, &params)?;
    }

    let result = with_threads(n_threads, || solve_static(&trial.model, Some(step_name), solve_limits))?;
    let grid_size = representative_grid_size(&trial.model)?;
    extract_run_outcome(&trial, &result, grid_size, requested_size, quantity, set_name)
}

fn scale_model_sizing(trial: &mut Session, factor: f64) -> Result<()> {
    if let Some(g) = trial.model.global_size() {
        trial.model.set_global_size(Some(g * factor))?;
    }
    let controls: Vec<(String, SizeControl)> = trial
        .model
        .size_controls()
        .iter()
        .map(|(n, c)| (n.clone(), SizeControl { region: c.region.clone(), size: c.size * factor, growth: c.growth }))
        .collect();
    for (name, ctrl) in controls {
        trial.model.set_size_control(&name, ctrl)?;
    }
    let seeds: Vec<Seed> = trial
        .model
        .seeds()
        .iter()
        .map(|seed| {
            let divisions = match seed.divisions {
                Divisions::Count(c) => {
                    let scaled = (f64::from(c) / factor).round().clamp(1.0, f64::from(MAX_SEED_COUNT)) as u32;
                    Divisions::Count(scaled)
                }
                Divisions::Size(h) => Divisions::Size(h * factor),
            };
            Seed { on: seed.on.clone(), divisions, bias: seed.bias, constraint: seed.constraint }
        })
        .collect();
    for seed in seeds {
        trial.model.set_seed(seed)?;
    }
    Ok(())
}

fn scaled_step_params(base: &Session, trial: &mut Session, st: &MeshStep, factor: f64) -> Result<Value> {
    let mut p = st.params.clone();
    if st.is_block {
        if let Some(arr) = p.get_mut("divisions").and_then(Value::as_array_mut) {
            for d in arr {
                if let Some(n) = d.as_u64() {
                    let scaled = ((n as f64) / factor).round().max(1.0) as u64;
                    *d = json!(scaled);
                }
            }
        }
        return Ok(p);
    }
    if st.is_mirror || st.is_post {
        return Ok(p);
    }
    if st.command == "mesh.plan.apply" {
        match p.get_mut("plan") {
            Some(Value::Object(plan_obj)) => {
                let orig_si = step_explicit_size(base, st)
                    .ok_or_else(|| EngineError::Params("cannot determine a base mesh size from `mesh.plan.apply`'s parameters".into()))?;
                plan_obj.insert("size".into(), json!({"value": orig_si * factor, "unit": "m"}));
            }
            Some(Value::String(name)) => {
                if let Some(mut saved) = trial.model.mesh_plan(name).cloned() {
                    saved.size *= factor;
                    trial.model.set_mesh_plan(name, saved)?;
                }
            }
            _ => {}
        }
        return Ok(p);
    }

    let orig_si = step_explicit_size(base, st).ok_or_else(|| {
        EngineError::Params(format!("cannot determine a base mesh size from `{}`'s parameters; mesh with an explicit `size` first", st.command))
    })?;
    let step_size_si = orig_si * factor;

    if let Some(obj) = p.as_object_mut() {
        obj.insert("size".into(), json!({"value": step_size_si, "unit": "m"}));

        // Keep shell chordal tolerance within `mesh.shell`'s 0.25 * size invariant.
        if st.command == "mesh.shell"
            && let Some(tol_v) = obj.get("tolerance").filter(|v| !v.is_null())
            && let Some(Ok(tol_si)) = crate::units::read(tol_v, Quantity::Length, base.journal_reads(&st.command))
            && tol_si > 0.25 * step_size_si
        {
            obj.insert("tolerance".into(), json!({"value": 0.25 * step_size_si, "unit": "m"}));
        }

        for count_key in ["layers", "segments"] {
            if let Some(n) = obj.get(count_key).and_then(Value::as_u64) {
                let scaled = ((n as f64) / factor).round().max(1.0) as u64;
                obj.insert(count_key.into(), json!(scaled));
            }
        }
    }
    Ok(p)
}

fn extract_run_outcome(
    trial: &Session,
    r: &StaticResult,
    grid_size: f64,
    requested_size: Option<f64>,
    quantity: StudyQuantity,
    set_name: Option<&str>,
) -> Result<RunOutcome> {
    let indices: Vec<usize> = match set_name {
        None => (0..r.nodes.len()).collect(),
        Some(name) => {
            let resolved = trial.model.resolve_set(name)?;
            let mut out = Vec::with_capacity(resolved.nodes.len());
            for label in &resolved.nodes {
                if let Ok(idx) = r.nodes.binary_search(label) {
                    out.push(idx);
                }
            }
            if out.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` resolved to no solved nodes on the refined mesh")));
            }
            out
        }
    };

    if indices.is_empty() {
        return Err(EngineError::Params("static solve produced no nodal results".into()));
    }

    let model_max_displacement = r.displacement.iter().map(|u| crate::results::magnitude(*u)).fold(0.0, f64::max);

    let mut best: Option<(usize, f64)> = None;
    let abs_cmp = quantity.prefers_abs();
    for idx in indices {
        let v = quantity.value_at(r, idx);
        if !v.is_finite() {
            continue;
        }
        let better = match best {
            None => true,
            Some((_, cur)) => {
                if abs_cmp {
                    v.abs() > cur.abs()
                } else {
                    v > cur
                }
            }
        };
        if better {
            best = Some((idx, v));
        }
    }

    let (best_idx, value) = best.ok_or_else(|| EngineError::Params("no finite nodal results found for the selected quantity".into()))?;
    let peak_node = *r.nodes.get(best_idx).ok_or_else(|| EngineError::Params("missing peak node".into()))?;
    let peak_at = trial.model.node(peak_node).map_or([0.0; 3], |n| n.xyz);

    Ok(RunOutcome {
        grid_size,
        requested_size,
        nodes: trial.model.nodes().len(),
        elements: trial.model.elements().len(),
        dofs: r.stats.dofs,
        equations: r.stats.equations,
        factor_entries: r.stats.factor_entries,
        value,
        peak_node,
        peak_at,
        model_max_displacement,
        warnings: r.warnings.clone(),
    })
}

#[allow(clippy::too_many_arguments)]
fn format_reply(
    s: &Session,
    step_name: &str,
    quantity: StudyQuantity,
    set_name: Option<&str>,
    tolerance: f64,
    reference: Option<f64>,
    runs: &[RunOutcome],
    analysis: &crate::convergence::StudyAnalysis,
) -> Result<Value> {
    let display = s.units();
    let show = |q: Quantity, v: f64| display.express(q, v).map_err(|e| EngineError::Params(e.to_string()));
    let val_q = quantity.unit_quantity();

    let mut run_rows = Vec::with_capacity(runs.len());
    for (i, r) in runs.iter().enumerate() {
        let step_change = if i == 0 || r.value == 0.0 {
            None
        } else {
            let prev = runs.get(i - 1).map(|p| p.value).unwrap_or(0.0);
            Some((r.value - prev).abs() / r.value.abs())
        };
        let requested_size = r.requested_size.map(|sz| show(Quantity::Length, sz)).transpose()?;
        run_rows.push(json!({
            "size": show(Quantity::Length, r.grid_size)?,
            "requested_size": requested_size,
            "nodes": r.nodes,
            "elements": r.elements,
            "dofs": r.dofs,
            "equations": r.equations,
            "factor_entries": r.factor_entries,
            "value": show(val_q, r.value)?,
            "node": r.peak_node,
            "at": [show(Quantity::Length, r.peak_at[0])?, show(Quantity::Length, r.peak_at[1])?, show(Quantity::Length, r.peak_at[2])?],
            "max_displacement": show(Quantity::Length, r.model_max_displacement)?,
            "relative_change": step_change,
        }));
    }

    let extrapolated = analysis.primary.extrapolated.map(|v| show(val_q, v)).transpose()?;
    let reference_shown = reference.map(|v| show(val_q, v)).transpose()?;
    let disp_ext = analysis.displacement.extrapolated.map(|v| show(Quantity::Length, v)).transpose()?;

    let mut warnings = analysis.warnings.clone();
    for r in runs {
        for w in &r.warnings {
            if !warnings.contains(w) {
                warnings.push(w.clone());
            }
        }
    }

    Ok(json!({
        "step": step_name,
        "quantity": quantity.id(),
        "set": set_name,
        "status": analysis.status.as_str(),
        "converged": analysis.converged,
        "singular": analysis.singular,
        "tolerance": tolerance,
        "apparent_order": analysis.primary.apparent_order,
        "extrapolated": extrapolated,
        "relative_change": analysis.primary.relative_change,
        "estimated_error": analysis.primary.estimated_error,
        "gci": analysis.primary.gci,
        "reference": reference_shown,
        "reference_error": analysis.reference_error,
        "extrapolated_reference_error": analysis.extrapolated_reference_error,
        "displacement": {
            "status": analysis.displacement_status.as_str(),
            "apparent_order": analysis.displacement.apparent_order,
            "extrapolated": disp_ext,
            "relative_change": analysis.displacement.relative_change,
            "estimated_error": analysis.displacement.estimated_error,
            "gci": analysis.displacement.gci,
        },
        "runs": run_rows,
        "warnings": warnings,
        "units": {
            "length": display.symbol(Quantity::Length),
            "value": display.symbol(val_q),
        },
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_geometry::sample::{Plate, plate_design};
    use fieldcraft_model::{ElementKind, Model};

    /// `representative_grid_size` computes `(V/N)^(1/3)` in 3D, `(A/N)^(1/2)` in 2D and `L/N` in 1D.
    #[test]
    fn representative_grid_size_matches_celik_step_1_in_1d_2d_and_3d() {
        // 3D: 2 × 4 × 1 m box split into 2 × 2 × 1 = 4 hex8 elements -> V = 8, N = 4 -> h = 2^(1/3).
        let mut s3 = Session::default();
        s3.execute(
            "mesh.block",
            &json!({
                "body": "B",
                "kind": "hex8",
                "corners": [[0, 0, 0], [2000, 0, 0], [2000, 4000, 0], [0, 4000, 0], [0, 0, 1000], [2000, 0, 1000], [2000, 4000, 1000], [0, 4000, 1000]],
                "divisions": [2, 2, 1]
            }),
        )
        .unwrap();
        let h3 = representative_grid_size(&s3.model).unwrap();
        assert!((h3 - libm::cbrt(2.0)).abs() < 1e-12, "h3 = {h3}");

        // 2D: 6 × 3 m rectangle split into 3 × 2 = 6 quad8 elements -> A = 18, N = 6 -> h = sqrt(3).
        let mut s2 = Session::default();
        s2.execute(
            "mesh.block",
            &json!({
                "body": "P",
                "kind": "quad8",
                "corners": [[0, 0, 0], [6000, 0, 0], [6000, 3000, 0], [0, 3000, 0]],
                "divisions": [3, 2]
            }),
        )
        .unwrap();
        let h2 = representative_grid_size(&s2.model).unwrap();
        assert!((h2 - 3.0_f64.sqrt()).abs() < 1e-12, "h2 = {h2}");

        // 1D: 2 rod2 elements of lengths 1.0 m and 3.0 m -> L = 4.0, N = 2 -> h = 2.0 m.
        let mut m1 = Model::default();
        m1.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m1.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m1.set_node(3, [4.0, 0.0, 0.0]).unwrap();
        m1.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
        m1.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
        let h1 = representative_grid_size(&m1).unwrap();
        assert!((h1 - 2.0).abs() < 1e-12, "h1 = {h1}");
    }

    /// `mesh.block` with 3 divisions and default `ratio = 1.5` produces rounded divisions
    /// `3 -> 5 -> 7` (`N = 27, 125, 343` hex8 elements). Measuring `h = (V/N)^(1/3)` on each
    /// solved mesh gives the exact actual sizes `L/3, L/5, L/7` (not nominal `L/3, L/4.5, L/6.75`)
    /// and recovers the true second-order bending rate `p ≈ 2` (rather than the nominal-ratio
    /// distortion `> 3`) on a singularity-free pure-bending block (`ν = 0`).
    #[test]
    fn block_mesh_with_rounded_divisions_measures_actual_grid_size() {
        // 10 × 10 × 10 mm hex8 cube under pure bending moment M_z = 1000 N·mm (ν = 0, no corner
        // singularity): full-integration hex8 parasitic shear gives O(h^2) displacement error.
        let mut s = Session::default();
        let script = json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "Beam",
                    "kind": "hex8",
                    "corners": [
                        [0, -5, 0], [10, -5, 0], [10, 5, 0], [0, 5, 0],
                        [0, -5, 10], [10, -5, 10], [10, 5, 10], [0, 5, 10]
                    ],
                    "divisions": [3, 3, 3],
                    "faces": {"1": "back", "4": "tip", "6": "root"},
                    "edges": [{"corners": [1, 5], "name": "pin"}]
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Beam"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Beam", "face": "root"}]}},
            {"command": "model.set.create", "params": {"name": "back", "geometry": [{"body": "Beam", "face": "back"}]}},
            {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Beam", "face": "tip"}]}},
            {"command": "model.set.create", "params": {"name": "pin", "geometry": [{"body": "Beam", "edge": "pin"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.0}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "sym_x", "type": "symmetry", "target": {"set": "root"}, "plane": "x"}},
            {"command": "model.boundary_condition.create", "params": {"name": "sym_z", "type": "symmetry", "target": {"set": "back"}, "plane": "z"}},
            {"command": "model.boundary_condition.create", "params": {"name": "hold_y", "type": "displacement", "target": {"set": "pin"}, "values": [null, 0.0, null, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "bend", "type": "remote_load", "set": "tip", "point": [10.0, 0.0, 5.0], "moment": [0.0, 0.0, 1000.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["sym_x", "sym_z", "hold_y"], "loads": ["bend"]}},
        ]);
        s.run_script(&script).unwrap();

        // Exact tip corner displacement magnitude: |u| = sqrt(u_x^2 + u_y^2) = sqrt(2) * M L^2 / (2 E I).
        let exact_disp = 2.0_f64.sqrt() * 1000.0 * 100.0 / (2.0 * 210_000.0 * (10_000.0 / 12.0));
        let out = s
            .execute("results.convergence", &json!({"step": "Load", "quantity": "displacement", "levels": 3, "ratio": 1.5, "reference": exact_disp}))
            .unwrap();
        let runs = out["runs"].as_array().unwrap();
        assert_eq!(runs.len(), 3, "{out}");
        assert_eq!(runs[0]["elements"], 27, "{out}");
        assert_eq!(runs[1]["elements"], 125, "{out}");
        assert_eq!(runs[2]["elements"], 343, "{out}");
        // Actual measured grid sizes (mm): (1000/27)^(1/3) = 10/3, (1000/125)^(1/3) = 2, (1000/343)^(1/3) = 10/7.
        assert!((runs[0]["size"].as_f64().unwrap() - 10.0 / 3.0).abs() < 1e-9, "{out}");
        assert!((runs[1]["size"].as_f64().unwrap() - 10.0 / 5.0).abs() < 1e-9, "{out}");
        assert!((runs[2]["size"].as_f64().unwrap() - 10.0 / 7.0).abs() < 1e-9, "{out}");
        // Using measured h avoids the nominal-ratio (> 2.8) overshoot, keeps GCI conservatively
        // above the true analytical error, and extrapolates to within 0.2% of the closed form.
        let p = out["apparent_order"].as_f64().unwrap();
        let v = [0, 1, 2].map(|i| runs[i]["value"].as_f64().unwrap());
        let nominal_p = libm::log((v[0] - v[1]) / (v[1] - v[2])) / libm::log(1.5);
        assert!((1.5..2.2).contains(&p), "expected physical order <= 2 from measured h, got {p}: {out}");
        assert!(nominal_p > 2.5 && p < nominal_p - 0.8, "measured p={p}, nominal_p={nominal_p}: {out}");
        assert!(out["gci"].as_f64().unwrap() > out["reference_error"].as_f64().unwrap(), "{out}");
        assert!(out["extrapolated_reference_error"].as_f64().unwrap() < 0.002, "{out}");
    }

    /// `deck.read` of a hex mesh followed by `geometry.open` into that model leaves no meshing
    /// step in the journal: `results.convergence` must refuse with "no parametric meshing step"
    /// instead of synthesizing `mesh.hex.generate` and remeshing a different mesh family.
    #[test]
    fn deck_read_then_geometry_open_refuses_without_parametric_mesher() {
        let dir = crate::tests::TempDir::new();
        let inp_path = dir.path().join("hex_box.inp");
        let sc_path = dir.path().join("box.solidcraft");

        // Write a minimal hex8 linear static model as an Abaqus deck.
        let mut src = Session::default();
        src.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "Box",
                    "kind": "hex8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]],
                    "divisions": [2, 2, 2],
                    "faces": {"6": "root", "4": "tip"}
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Box"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Box", "face": "root"}]}},
            {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Box", "face": "tip"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"set": "tip"}, "vector": [100.0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();
        src.execute("deck.write", &json!({"format": "abaqus", "path": inp_path.to_str().unwrap()})).unwrap();

        // Save a matching SolidCraft box design.
        let box_bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Box"}}]}).to_string(),
        )
        .unwrap();
        std::fs::write(&sc_path, &box_bytes).unwrap();

        // Import the deck, then open the design into that model (no meshing command in journal).
        let mut s = Session::default();
        s.execute("deck.read", &json!({"format": "abaqus", "path": inp_path.to_str().unwrap()})).unwrap();
        s.execute("geometry.open", &json!({"path": sc_path.to_str().unwrap()})).unwrap();
        let before = s.model.clone();

        let err = s.execute("results.convergence", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(err.contains("no parametric meshing step"), "unexpected error: {err}");
        assert_eq!(s.model, before, "refused convergence study must not mutate the model");
    }

    /// A journalled mesher invoked without its own `size` parameter (even when a global size or
    /// automatic size exists) is refused rather than guessed, and explicit `sizes` on a
    /// `mesh.block`-only model is refused.
    #[test]
    fn mesher_without_explicit_size_parameter_is_refused() {
        let bytes = plate_design(&Plate { width: 40.0, depth: 20.0, thickness: 5.0, hole_diameter: 8.0, hole_halves: false }).unwrap();
        let design = std::sync::Arc::new(fieldcraft_geometry::open_design(&bytes).unwrap());
        let body = design.bodies[0].name.clone();
        let faces = design.bodies[0].faces();
        let x_min_face = faces.iter().find(|f| f.name.ends_with(":l3")).unwrap().name.clone();
        let x_max_face = faces.iter().find(|f| f.name.ends_with(":l1")).unwrap().name.clone();

        // Global size set, but `mesh.tet.generate` itself omits `size`: refused.
        let mut s = Session { design: Some(design), ..Session::default() };
        s.run_script(&json!([
            {"command": "mesh.size.global", "params": {"size": 6.0}},
            {"command": "mesh.tet.generate", "params": {"body": body}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": body}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": body, "face": x_min_face}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": body, "face": x_max_face}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "pressure", "set": "right", "magnitude": -10.0}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();
        let err = s.execute("results.convergence", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(err.contains("explicit `size`"), "unexpected error: {err}");

        // Explicit `sizes` on `mesh.block` (which takes divisions, not a size): refused.
        let mut sb = Session::default();
        sb.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "B",
                    "kind": "quad4",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]],
                    "divisions": [2, 2],
                    "edges": [{"corners": [4, 1], "name": "left"}, {"corners": [2, 3], "name": "right"}]
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "B", "edge": "left"}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "B", "edge": "right"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();
        let err = sb.execute("results.convergence", &json!({"step": "Load", "sizes": [5.0, 2.5, 1.25]})).unwrap_err().to_string();
        assert!(err.contains("mesh.block"), "unexpected error: {err}");
    }

    /// Plate with a circular hole (Kirsch problem, 2D plane stress quarter model):
    /// peak stress stabilizes monotonically toward 3 * sigma_0, with positive apparent order
    /// and bounded discretization and reference errors.
    #[test]
    fn kirsch_plate_with_hole_converges_to_known_stress_concentration() {
        let a = 6.0_f64; // hole radius (mm)
        let w = 60.0_f64; // half-width = 10 * a (mm); Howland finite-width SCF = 3.0235
        let s0 = 10.0_f64; // remote tension (MPa)
        let arc_pts = 16usize;
        let mut polygon: Vec<[f64; 2]> = Vec::new();
        for i in 0..=arc_pts {
            let th = (std::f64::consts::FRAC_PI_2) * (i as f64) / (arc_pts as f64);
            polygon.push([a * th.cos(), a * th.sin()]);
        }
        polygon.push([0.0, w]);
        polygon.push([w, w]);
        polygon.push([w, 0.0]);

        let mut s = Session::default();
        let mesh_params = json!({"name": "Plate", "kind": "quad8", "size": 4.5, "polygon": polygon});
        let r = s.execute("mesh.planar", &mesh_params).unwrap();
        let edges = r["edges"].as_array().unwrap();
        // Polygon vertices: 0..=16 are along the quarter arc,
        // last four edges: (0, a)->(0, w) on x=0, (0, w)->(w, w), (w, w)->(w, 0), (w, 0)->(a, 0) on y=0.
        let n_edges = edges.len();
        let sym_x_edge = format!("e{}", n_edges - 3);
        let right_edge = format!("e{}", n_edges - 1);
        let sym_y_edge = format!("e{n_edges}");

        let model_cmds = json!([
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Plate"}]}},
            {"command": "model.set.create", "params": {"name": "sym_x", "geometry": [{"body": "Plate", "edge": sym_x_edge}]}},
            {"command": "model.set.create", "params": {"name": "sym_y", "geometry": [{"body": "Plate", "edge": sym_y_edge}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "Plate", "edge": right_edge}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "ux0", "type": "displacement", "target": {"set": "sym_x"}, "values": [0.0, null, null, null, null, null]}},
            {"command": "model.boundary_condition.create", "params": {"name": "uy0", "type": "displacement", "target": {"set": "sym_y"}, "values": [null, 0.0, null, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [s0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["ux0", "uy0"], "loads": ["pull"]}},
        ]);
        s.run_script(&model_cmds).unwrap();

        let exact_peak = 3.0235 * s0;
        let out = s
            .execute(
                "results.convergence",
                &json!({"step": "Load", "quantity": "stress_xx", "sizes": [4.5, 2.25, 1.125], "tolerance": 0.03, "reference": exact_peak}),
            )
            .unwrap();
        assert_eq!(out["singular"], false, "{out}");
        assert!(matches!(out["status"].as_str(), Some("converged" | "converging")), "{out}");
        assert!(out["apparent_order"].as_f64().unwrap() > 0.5, "{out}");
        assert!(out["reference_error"].as_f64().unwrap() < 0.03, "{out}");
        assert!(out["estimated_error"].as_f64().unwrap() < 0.03, "{out}");
        assert!(out["gci"].as_f64().unwrap() < 0.04, "{out}");
    }

    /// 3D SolidCraft plate with a through hole (`sample::plate_design`):
    /// `mesh.tet.generate` converges monotonically on `von_mises`.
    #[test]
    fn solid_plate_with_hole_tet_mesh_converges() {
        let bytes = plate_design(&Plate { width: 60.0, depth: 30.0, thickness: 5.0, hole_diameter: 10.0, hole_halves: false }).unwrap();
        let mut s = Session { design: Some(std::sync::Arc::new(fieldcraft_geometry::open_design(&bytes).unwrap())), ..Session::default() };
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        let faces = s.design.as_ref().unwrap().bodies[0].faces();
        // Find x=0 and x=60 faces by centroid/name (`F2:side:l3` / `F2:side:l1` or inspect).
        let x_min_face = faces.iter().find(|f| f.name.ends_with(":l3")).unwrap().name.clone();
        let x_max_face = faces.iter().find(|f| f.name.ends_with(":l1")).unwrap().name.clone();
        let script = json!([
            {"command": "mesh.tet.generate", "params": {"body": body, "size": 6.0, "order": "quadratic"}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": body}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": body, "face": x_min_face}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": body, "face": x_max_face}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "pressure", "set": "right", "magnitude": -10.0}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]);
        s.run_script(&script).unwrap();

        let out = s.execute("results.convergence", &json!({"step": "Load", "sizes": [8.0, 4.0, 2.0], "tolerance": 0.15})).unwrap();
        assert_eq!(out["singular"], false, "{out}");
        assert_eq!(out["converged"], true, "{out}");
        let runs = out["runs"].as_array().unwrap();
        assert_eq!(runs.len(), 3, "{out}");
        assert!(runs[2]["elements"].as_u64().unwrap() > runs[0]["elements"].as_u64().unwrap(), "{out}");
        assert!(out["relative_change"].as_f64().unwrap() < 0.02, "{out}");
    }

    /// Sharp 90-degree re-entrant corner (L-bracket with zero fillet radius):
    /// peak von Mises stress diverges monotonically as mesh refines (`p <= 0`) while
    /// displacement converges, so `results.convergence` reports `singular: true`.
    #[test]
    fn sharp_reentrant_corner_is_flagged_singular() {
        // L-shape in XY: (0,0)-(20,0)-(20,10)-(10,10)-(10,20)-(0,20), sharp corner at (10,10).
        // Three quad8 blocks via mesh.block, clamped on top y=20, loaded on right x=20.
        let mut s = Session::default();
        let script = json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "L",
                    "kind": "quad8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]],
                    "divisions": [4, 4],
                    "edges": [{"corners": [1, 2], "name": "bottom"}]
                }
            },
            {
                "command": "mesh.block",
                "params": {
                    "body": "L",
                    "kind": "quad8",
                    "corners": [[10, 0, 0], [20, 0, 0], [20, 10, 0], [10, 10, 0]],
                    "divisions": [4, 4],
                    "edges": [{"corners": [1, 2], "name": "bottom"}, {"corners": [2, 3], "name": "right"}]
                }
            },
            {
                "command": "mesh.block",
                "params": {
                    "body": "L",
                    "kind": "quad8",
                    "corners": [[0, 10, 0], [10, 10, 0], [10, 20, 0], [0, 20, 0]],
                    "divisions": [4, 4],
                    "edges": [{"corners": [3, 4], "name": "top"}]
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "L"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "L", "edge": "top"}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "L", "edge": "right"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "top"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [0.0, -10.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]);
        s.run_script(&script).unwrap();
        let before_nodes = s.model.nodes().len();
        let before_elements = s.model.elements().len();

        let out = s.execute("results.convergence", &json!({"step": "Load", "levels": 3, "ratio": 2.0})).unwrap();
        assert_eq!(out["status"], "singular", "{out}");
        assert_eq!(out["singular"], true, "{out}");
        assert_eq!(out["converged"], false, "{out}");
        assert!(out["apparent_order"].as_f64().is_some_and(|p| p <= 0.0), "{out}");
        assert!(!out["warnings"].as_array().unwrap().is_empty(), "{out}");
        // Session model is untouched after the study.
        assert_eq!(s.model.nodes().len(), before_nodes);
        assert_eq!(s.model.elements().len(), before_elements);
    }

    /// Hostile inputs and unsupported states are refused cleanly without panicking or mutating.
    #[test]
    fn hostile_params_never_panic() {
        let mut defined = Session::default();
        crate::cmd::define::tests::defined_bar(&mut defined);
        assert!(defined.execute("results.convergence", &json!({})).unwrap_err().to_string().contains("no parametric meshing step"));

        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "B",
                    "kind": "quad8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 5, 0], [0, 5, 0]],
                    "divisions": [2, 2],
                    "edges": [{"corners": [4, 1], "name": "left"}, {"corners": [2, 3], "name": "right"}]
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "B", "edge": "left"}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "B", "edge": "right"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();

        for p in [
            json!({"levels": 2}),
            json!({"levels": 99}),
            json!({"ratio": 1.0}),
            json!({"ratio": 1.2}),
            json!({"ratio": 10.0}),
            json!({"tolerance": 0.0}),
            json!({"tolerance": 1.0}),
            json!({"quantity": "bogus"}),
            json!({"step": "Modes"}),
            json!({"step": "Missing"}),
            json!({"set": "Missing"}),
        ] {
            let err = s.execute("results.convergence", &p).unwrap_err();
            assert!(!matches!(err, EngineError::Internal { .. }), "unexpected internal error for {p}: {err}");
        }

        // Exercise the four malformed `sizes` cases on a size-based mesher fixture so they
        // reach `resolve_schedule` count, positivity and distinctness checks (not block refusal).
        let bytes = plate_design(&Plate { width: 40.0, depth: 20.0, thickness: 5.0, hole_diameter: 8.0, hole_halves: false }).unwrap();
        let design = std::sync::Arc::new(fieldcraft_geometry::open_design(&bytes).unwrap());
        let body = design.bodies[0].name.clone();
        let faces = design.bodies[0].faces();
        let x_min_face = faces.iter().find(|f| f.name.ends_with(":l3")).unwrap().name.clone();
        let x_max_face = faces.iter().find(|f| f.name.ends_with(":l1")).unwrap().name.clone();
        let mut sized = Session { design: Some(design), ..Session::default() };
        sized
            .run_script(&json!([
                {"command": "mesh.tet.generate", "params": {"body": body, "size": 8.0}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": body}]}},
                {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": body, "face": x_min_face}]}},
                {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": body, "face": x_max_face}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
                {"command": "model.load.create", "params": {"name": "pull", "type": "pressure", "set": "right", "magnitude": -10.0}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
            ]))
            .unwrap();
        for (p, expect) in [
            (json!({"step": "Load", "sizes": []}), "3 to 16"),
            (json!({"step": "Load", "sizes": [1.0, 0.5]}), "3 to 16"),
            (json!({"step": "Load", "sizes": [1.0, -2.0, 0.5]}), "above 0"),
            (json!({"step": "Load", "sizes": [1.0, 1.0, 0.5]}), "distinct"),
        ] {
            let err = sized.execute("results.convergence", &p).unwrap_err();
            assert!(!matches!(err, EngineError::Internal { .. }), "unexpected internal error for {p}: {err}");
            let msg = err.to_string();
            assert!(msg.contains(expect), "expected `{expect}` in error for {p}, got: {msg}");
        }
    }

    /// `mesh.mirror` recorded without explicit `bodies` mirrors only the source bodies built
    /// before it, clears prior mirror images per trial, and refines both halves together.
    #[test]
    fn mirror_without_explicit_bodies_refines_both_halves() {
        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "Half",
                    "kind": "hex8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 4, 0], [0, 4, 0], [0, 0, 4], [10, 0, 4], [10, 4, 4], [0, 4, 4]],
                    "divisions": [2, 1, 1],
                    "faces": {"6": "root"}
                }
            },
            {
                "command": "mesh.mirror",
                "params": {"plane": {"point": [10, 0, 0], "normal": [1, 0, 0]}}
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Half"}, {"body": "Half/mirror"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Half", "face": "root"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "weight", "type": "gravity", "acceleration": [0.0, 0.0, -9810.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["weight"]}},
        ]))
        .unwrap();

        let out = s.execute("results.convergence", &json!({"step": "Load", "levels": 3, "ratio": 2.0})).unwrap();
        let runs = out["runs"].as_array().unwrap();
        assert_eq!(runs.len(), 3, "{out}");
        // Level 1: 2*1*1 * 2 halves = 4; level 2: 4*2*2 * 2 = 32; level 3: 8*4*4 * 2 = 256.
        assert_eq!(runs[0]["elements"], 4, "{out}");
        assert_eq!(runs[1]["elements"], 32, "{out}");
        assert_eq!(runs[2]["elements"], 256, "{out}");
    }

    /// Clearing one body via `mesh.clear` drops it from trial remeshing whether the preceding
    /// mesher listed `bodies` explicitly or defaulted to every body.
    #[test]
    fn cleared_body_drops_from_plan_with_and_without_explicit_bodies() {
        let script = json!({"commands": [
            {"command": "solid.box", "params": {"length": 10, "width": 5, "height": 5, "corner": [0, 0, 0], "body_name": "Left"}},
            {"command": "solid.box", "params": {"length": 10, "width": 5, "height": 5, "corner": [25, 0, 0], "body_name": "Right"}}
        ]});
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let design = std::sync::Arc::new(fieldcraft_geometry::open_design(&bytes).unwrap());
        let left_faces = design.bodies.iter().find(|b| b.name == "Left").unwrap().faces();
        let fix_face = left_faces[0].name.clone();
        let push_face = left_faces[1].name.clone();

        let run_case = |explicit_bodies: bool| -> u64 {
            let mut s = Session { design: Some(design.clone()), ..Session::default() };
            let mesh_params = if explicit_bodies { json!({"bodies": ["Left", "Right"], "size": 5.0}) } else { json!({"size": 5.0}) };
            s.execute("mesh.tet.generate", &mesh_params).unwrap();
            s.execute("mesh.clear", &json!({"bodies": ["Right"]})).unwrap();
            s.run_script(&json!([
                {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "Left"}]}},
                {"command": "model.set.create", "params": {"name": "fix", "geometry": [{"body": "Left", "face": fix_face}]}},
                {"command": "model.set.create", "params": {"name": "push", "geometry": [{"body": "Left", "face": push_face}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "left", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "fix"}}},
                {"command": "model.load.create", "params": {"name": "press", "type": "pressure", "set": "push", "magnitude": -5.0}},
                {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["press"]}},
            ]))
            .unwrap();
            let out = s.execute("results.convergence", &json!({"step": "Load", "sizes": [6.0, 4.0, 2.5], "tolerance": 0.2})).unwrap();
            out["runs"][0]["elements"].as_u64().unwrap()
        };

        let mut single = Session { design: Some(design.clone()), ..Session::default() };
        single.execute("mesh.tet.generate", &json!({"body": "Left", "size": 6.0})).unwrap();
        let left_only_at_6 = single.model.elements().len() as u64;

        assert_eq!(run_case(true), left_only_at_6);
        assert_eq!(run_case(false), left_only_at_6);
    }

    /// Label-only sets referenced by couplings or ties (not only step BCs/loads) are refused.
    #[test]
    fn non_geometry_set_on_coupling_and_tie_is_refused() {
        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "B",
                    "kind": "quad8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 5, 0], [0, 5, 0]],
                    "divisions": [2, 2],
                    "edges": [{"corners": [4, 1], "name": "left"}, {"corners": [2, 3], "name": "right"}]
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "B", "edge": "left"}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "B", "edge": "right"}]}},
            {"command": "model.set.create", "params": {"name": "pin_nodes", "nodes": [1]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [10.0, 2.5, 0.0]}},
            {"command": "model.coupling.create", "params": {"name": "Cpl", "reference_point": "RP", "set": "pin_nodes", "kind": "kinematic"}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();
        let err = s.execute("results.convergence", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(err.contains("pin_nodes") && err.contains("pure geometry"), "{err}");

        s.model.remove_coupling("Cpl").unwrap();
        s.model.add_tie("T", fieldcraft_model::Tie::new("right", "pin_nodes")).unwrap();
        let err_tie = s.execute("results.convergence", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(err_tie.contains("pin_nodes") && err_tie.contains("pure geometry"), "{err_tie}");
    }

    /// Replacing an earlier `mesh.hex.project` with a supported parametric mesher clears the
    /// projection block and lets `results.convergence` run.
    #[test]
    fn replaced_hex_projection_is_accepted_and_remaining_orphan_refused() {
        let script = json!({"commands": [{"command": "solid.box", "params": {"length": 10, "width": 5, "height": 5, "body_name": "Box"}}]});
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let design = std::sync::Arc::new(fieldcraft_geometry::open_design(&bytes).unwrap());
        let (fix_face, push_face) = {
            let faces = design.bodies[0].faces();
            (faces[0].name.clone(), faces[1].name.clone())
        };

        let mut s = Session { design: Some(design), ..Session::default() };
        s.execute("mesh.hex.project", &json!({"body": "Box"})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "Box", "size": 5.0})).unwrap();
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Box"}]}},
            {"command": "model.set.create", "params": {"name": "fix", "geometry": [{"body": "Box", "face": fix_face}]}},
            {"command": "model.set.create", "params": {"name": "push", "geometry": [{"body": "Box", "face": push_face}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "fix"}}},
            {"command": "model.load.create", "params": {"name": "press", "type": "pressure", "set": "push", "magnitude": -5.0}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["press"]}},
        ]))
        .unwrap();
        assert!(s.execute("results.convergence", &json!({"step": "Load", "sizes": [6.0, 4.0, 2.5], "tolerance": 0.2})).is_ok());

        // An unreplaced orphan body alongside a parameterized body is still refused.
        s.journal.insert(0, ("mesh.import.orphan".into(), json!({"body": "Orphan"})));
        let err = s.execute("results.convergence", &json!({"step": "Load", "sizes": [6.0, 4.0, 2.5]})).unwrap_err().to_string();
        assert!(err.contains("orphan"), "{err}");
    }

    /// Solver warnings from individual trial runs are forwarded into the study reply `warnings`,
    /// and a zero run value reports `relative_change: null`.
    #[test]
    fn solver_warnings_forwarded_and_zero_value_relative_change_is_null() {
        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "B",
                    "kind": "hex8",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 4, 0], [0, 4, 0], [0, 0, 4], [10, 0, 4], [10, 4, 4], [0, 4, 4]],
                    "divisions": [2, 1, 1],
                    "faces": {"6": "root", "4": "tip"}
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "B", "face": "root"}]}},
            {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "B", "face": "tip"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {
                "command": "model.boundary_condition.create",
                "params": {"name": "cyl", "type": "cylindrical", "target": {"set": "tip"}, "origin": [10.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radial": 0.0}
            },
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [100.0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp", "cyl"], "loads": ["push"]}},
        ]))
        .unwrap();
        let out = s.execute("results.convergence", &json!({"step": "Load", "levels": 3, "ratio": 2.0})).unwrap();
        let warnings: Vec<&str> = out["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
        assert!(warnings.iter().any(|w| w.contains("axis")), "{warnings:?}");

        let runs = [
            RunOutcome {
                grid_size: 4.0,
                requested_size: Some(4.0),
                nodes: 10,
                elements: 4,
                dofs: 30,
                equations: 24,
                factor_entries: 100,
                value: 10.0,
                peak_node: 1,
                peak_at: [0.0; 3],
                model_max_displacement: 0.1,
                warnings: vec![],
            },
            RunOutcome {
                grid_size: 2.0,
                requested_size: Some(2.0),
                nodes: 20,
                elements: 8,
                dofs: 60,
                equations: 54,
                factor_entries: 200,
                value: 0.0,
                peak_node: 1,
                peak_at: [0.0; 3],
                model_max_displacement: 0.1,
                warnings: vec!["synthetic solver note".into()],
            },
            RunOutcome {
                grid_size: 1.0,
                requested_size: Some(1.0),
                nodes: 40,
                elements: 16,
                dofs: 120,
                equations: 114,
                factor_entries: 400,
                value: 5.0,
                peak_node: 1,
                peak_at: [0.0; 3],
                model_max_displacement: 0.1,
                warnings: vec![],
            },
        ];
        let analysis = analyze(
            &[
                Sample { size: 4.0, value: 10.0, displacement: 0.1 },
                Sample { size: 2.0, value: 0.0, displacement: 0.1 },
                Sample { size: 1.0, value: 5.0, displacement: 0.1 },
            ],
            false,
            0.05,
            None,
        )
        .unwrap();
        let reply = format_reply(&s, "Load", StudyQuantity::VonMises, None, 0.05, None, &runs, &analysis).unwrap();
        assert!(reply["runs"][1]["relative_change"].is_null(), "{reply}");
        assert_eq!(reply["runs"][2]["relative_change"], json!(1.0), "{reply}");
        assert!(reply["warnings"].as_array().unwrap().contains(&json!("synthetic solver note")), "{reply}");
    }

    #[test]
    fn label_based_mesh_tag_is_refused_and_named_or_unit_plans_resolve_si_size() {
        // 1. Label-based `mesh.tag` cannot be replayed unchanged across refined meshes.
        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "B",
                    "kind": "quad4",
                    "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]],
                    "divisions": [2, 2],
                    "edges": [{"corners": [4, 1], "name": "left"}, {"corners": [2, 3], "name": "right"}]
                }
            },
            {"command": "mesh.tag", "params": {"geometry": {"body": "B", "vertex": "corner"}, "nodes": [3]}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "B"}]}},
            {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "B", "edge": "left"}]}},
            {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "B", "edge": "right"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
            {"command": "model.load.create", "params": {"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        ]))
        .unwrap();
        let err = s.execute("results.convergence", &json!({"step": "Load"})).unwrap_err().to_string();
        assert!(err.contains("mesh.tag"), "expected label-based mesh.tag refusal, got: {err}");

        // 2. Named MeshPlan stores `size` in SI metres (0.004 m for 4 mm), not double-converted.
        let box_bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Box"}}]}).to_string(),
        )
        .unwrap();
        let design = std::sync::Arc::new(fieldcraft_geometry::open_design(&box_bytes).unwrap());
        let mut sp = Session { design: Some(design), ..Session::default() };
        sp.model
            .set_mesh_plan(
                "Plan4mm",
                fieldcraft_model::MeshPlan {
                    body: "Box".into(),
                    size: 0.004,
                    tolerance: None,
                    layers: 1,
                    mesher: fieldcraft_model::PlanMesher::default(),
                    direction: None,
                    directions: Vec::new(),
                    features: Vec::new(),
                    cuts: Vec::new(),
                    rings: Vec::new(),
                    copies: Vec::new(),
                    unmapped: Vec::new(),
                    notes: Vec::new(),
                },
            )
            .unwrap();
        let named_step = MeshStep {
            command: "mesh.plan.apply".into(),
            params: json!({"plan": "Plan4mm"}),
            bodies: vec!["Box".into()],
            is_block: false,
            is_mirror: false,
            is_post: false,
        };
        let si = step_explicit_size(&sp, &named_step).unwrap();
        assert!((si - 0.004).abs() < 1e-12, "named plan size must stay 0.004 m, got {si}");

        // 3. Inline `mesh.plan.apply` with string `"size": "4 mm"` resolves targets cleanly.
        let inline_params = json!({"plan": {"body": "Box", "size": "4 mm", "layers": 1}});
        let targets = mesher_targets(&sp, "mesh.plan.apply", &inline_params, crate::cmd::plan::plan_bodies).unwrap();
        assert_eq!(targets, vec!["Box".to_string()]);

        // 4. Unsupported mesh edit (`mesh.element.remove`) is refused while active, and cleared once
        //    a later remesh replaces the edited body.
        let mut s_edit = Session::default();
        let block_cmd = json!({
            "command": "mesh.block",
            "params": {
                "body": "B",
                "kind": "quad4",
                "corners": [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]],
                "divisions": [4, 4],
                "edges": [{"corners": [4, 1], "name": "left"}, {"corners": [2, 3], "name": "right"}]
            }
        });
        s_edit.run_script(&json!([block_cmd, {"command": "mesh.element.remove", "params": {"label": 6}}])).unwrap();
        let edit_err = extract_mesh_plan(&s_edit).err().expect("expected unsupported mesh edit refusal").to_string();
        assert!(edit_err.contains("mesh.element.remove"), "expected unsupported mesh edit refusal, got: {edit_err}");
        s_edit.execute("mesh.clear", &json!({"bodies": ["B"]})).unwrap();
        s_edit.execute("mesh.block", &block_cmd["params"]).unwrap();
        let plan_after_remesh = extract_mesh_plan(&s_edit).unwrap();
        assert_eq!(plan_after_remesh.len(), 1);

        // 5. Redefining a named mesh plan after it was applied (e.g. pointing it at another body
        //    without reapplying) must be refused instead of meshing the replacement target.
        let two_box_bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "BoxA"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "origin": [20, 0, 0], "body_name": "BoxB"}}
            ]})
            .to_string(),
        )
        .unwrap();
        let (_dir_two, two_path) = crate::tests::design_file(&two_box_bytes);
        let mut s_redef = Session::default();
        s_redef.execute("geometry.open", &json!({"path": two_path})).unwrap();
        s_redef.execute("mesh.plan", &json!({"body": "BoxA", "name": "P", "size": 5.0, "layers": 1})).unwrap();
        s_redef.execute("mesh.plan.apply", &json!({"plan": "P"})).unwrap();
        assert!(extract_mesh_plan(&s_redef).is_ok(), "unchanged named plan must extract cleanly");
        s_redef.execute("mesh.plan", &json!({"body": "BoxB", "name": "P", "size": 5.0, "layers": 1})).unwrap();
        let redef_err = extract_mesh_plan(&s_redef).err().expect("redefined named plan must be refused").to_string();
        assert!(redef_err.contains("`P`") && redef_err.contains("modified or deleted"), "got: {redef_err}");
    }
}
