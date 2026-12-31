//! Where the model is in the analysis workflow: the setup checklist ([`Session::progress`]).
//!
//! The stages run geometry, preparation, mesh, material, sets, section, boundary conditions,
//! loads, step, solve, results: each comes after every stage whose command provides what its own
//! command requires (a section needs a material and a set). Each has whether it is done, the
//! next one to do, still to do, blocked (its command cannot run yet) or optional, and the command
//! that provides it. It is a guide, never a gate: a script can define things in any order, and
//! [`crate::requirement`] still decides what each command needs.
//!
//! Each stage is a [`Requirement`] check (a count), and Solve also reads the model check's first
//! error, so the whole list costs one [`fieldcraft_model::Model::check`]: the desktop reads it
//! once per model change, and `model.check` returns it as `progress`.

use fieldcraft_model::{Procedure, Severity};
use serde::Serialize;
use serde_json::{Value, json};

use crate::Session;
use crate::requirement::Requirement;

/// A step of the analysis workflow, in order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    Geometry,
    /// Seeds and partitions that steer the mesh (optional).
    Prepare,
    Mesh,
    Material,
    Sets,
    Section,
    BoundaryConditions,
    Loads,
    Step,
    Solve,
    Results,
}

impl Stage {
    pub const ALL: [Stage; 11] = [
        Stage::Geometry,
        Stage::Prepare,
        Stage::Mesh,
        Stage::Material,
        Stage::Sets,
        Stage::Section,
        Stage::BoundaryConditions,
        Stage::Loads,
        Stage::Step,
        Stage::Solve,
        Stage::Results,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Stage::Geometry => "Geometry",
            Stage::Prepare => "Seeds & partitions",
            Stage::Mesh => "Mesh",
            Stage::Material => "Material",
            Stage::Section => "Section",
            Stage::Sets => "Sets",
            Stage::BoundaryConditions => "Boundary conditions",
            Stage::Loads => "Loads",
            Stage::Step => "Step",
            Stage::Solve => "Solve",
            Stage::Results => "Results",
        }
    }

    /// What it checks; its provider is the command the stage starts.
    fn requirement(self) -> Requirement {
        match self {
            Stage::Geometry => Requirement::Geometry,
            Stage::Prepare => Requirement::Seed,
            Stage::Mesh => Requirement::Analysable,
            Stage::Material => Requirement::Material,
            Stage::Section => Requirement::Section,
            Stage::Sets => Requirement::Set,
            Stage::BoundaryConditions => Requirement::BoundaryCondition,
            Stage::Loads => Requirement::Load,
            Stage::Step => Requirement::Step,
            Stage::Solve => Requirement::Result,
            Stage::Results => Requirement::ResultsShown,
        }
    }
}

/// Where a stage is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Done,
    /// The first stage still to do.
    Next,
    /// Still to do after the next one; its command can already run.
    Todo,
    /// Its command cannot run yet (`detail` says why).
    Blocked,
    /// Not done, and not needed for this model.
    Optional,
    /// Done, but what it was made from changed since (`detail` says what): a mesh made before
    /// its seeds or partitions changed.
    Outdated,
}

/// One row of the checklist.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct StageState {
    pub stage: Stage,
    pub label: &'static str,
    pub status: Status,
    /// The command that does it.
    pub command: &'static str,
    /// Active Mesh Block steps the dock can edit in place.
    #[serde(skip)]
    pub block_steps: Vec<usize>,
    /// Where that command is on the toolbar ("Properties › Material").
    pub place: String,
    /// What blocks the stage, why the mesh is outdated, or a warning about its block choices.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
}

impl Session {
    /// The setup checklist for the current model (one model check).
    pub fn progress(&self) -> Vec<StageState> {
        let first_error = self.model.check().into_iter().find(|d| d.severity == Severity::Error);
        self.progress_given(first_error.map(|d| d.to_string()))
    }

    /// The checklist, given the model check's first error (`model.check` has run it already).
    pub(crate) fn progress_given(&self, first_error: Option<String>) -> Vec<StageState> {
        let m = &self.model;
        let analysable = Requirement::Analysable.met(self);
        // Models without elements (point masses, fluid domains) need no material or section.
        let elementless = analysable && m.elements().is_empty();
        let modal_only = !m.steps().is_empty() && m.steps().iter().all(|st| matches!(st.procedure, Procedure::Frequency { .. }));
        // Transient dynamics may leave a body free and unloaded (a drop, a flight onto a wall: initial
        // velocities drive it): no support or load needed.
        let dynamic_only = !m.steps().is_empty() && m.steps().iter().all(|st| st.procedure.is_dynamic());
        // A model driven by a prescribed displacement or temperature needs no load either.
        let driven = m.boundary_conditions().values().any(|bc| bc.drives());
        let mut next_given = false;
        Stage::ALL
            .into_iter()
            .map(|stage| {
                let r = stage.requirement();
                let done = r.met(self) || (stage == Stage::Geometry && analysable);
                let optional = match stage {
                    Stage::Prepare => true,
                    Stage::Material | Stage::Section => elementless,
                    Stage::BoundaryConditions => dynamic_only,
                    Stage::Loads => modal_only || driven || dynamic_only,
                    _ => false,
                };
                let (block_steps, missing_plan) = if stage == Stage::Mesh && done { self.active_blocks() } else { (Vec::new(), None) };
                let command = if !block_steps.is_empty() {
                    "mesh.block"
                } else if stage == Stage::Mesh && done && self.design.is_none() && !m.elements().is_empty() {
                    "mesh.quality"
                } else {
                    r.provider()
                };
                let blocked = match crate::find_command(command).map(|spec| self.availability(spec)) {
                    Some(Err(u)) => Some(u.lines()),
                    _ if stage == Stage::Solve => first_error.clone(),
                    _ => None,
                };
                let outdated = if done && stage == Stage::Mesh { self.mesh_outdated() } else { None };
                let (status, mut detail) = if let Some(why) = outdated {
                    (Status::Outdated, Some(why))
                } else if done {
                    (Status::Done, None)
                } else if optional {
                    (Status::Optional, None)
                } else if blocked.is_some() {
                    next_given = true;
                    (Status::Blocked, blocked)
                } else if next_given {
                    (Status::Todo, None)
                } else {
                    next_given = true;
                    (Status::Next, None)
                };
                if let Some(plan) = missing_plan {
                    let text = detail.get_or_insert_default();
                    if !text.is_empty() {
                        text.push('\n');
                    }
                    text.push_str(&format!(
                        "Mesh plan `{plan}` is missing. Some listed blocks may have been replaced. Editing them may leave the current mesh unchanged."
                    ));
                }
                let place = crate::requirement::command_place(command);
                StageState { stage, label: stage.label(), status, command, block_steps, place, detail }
            })
            .collect()
    }
}

impl Session {
    /// Blocks add to a body. A later remesh or clear supersedes all earlier blocks on that body.
    fn active_blocks(&self) -> (Vec<usize>, Option<&str>) {
        if !self.journal.iter().any(|(cmd, _)| cmd == "mesh.block") {
            return (Vec::new(), None);
        }
        let tags = self.model.classification();
        let mut bodies: std::collections::BTreeSet<_> =
            tags.elements().values().filter_map(|t| tags.entity(t.region?)).map(|e| e.body.as_str()).collect();
        let mut blocks = Vec::new();
        let mut missing_plan = None;
        let mut warning = None;
        for (index, (cmd, params)) in self.journal.iter().enumerate().rev() {
            if let Some(replaced) = self.mesh_replacements.get(&index) {
                for body in replaced {
                    bodies.remove(body.as_str());
                }
                continue;
            }
            // Older files lack the actual replacements. Infer them from the command where possible.
            match cmd.as_str() {
                "mesh.import.orphan" => break,
                "geometry.open" if params["model"] == "new" => break,
                "mesh.block" => {
                    if params["body"].as_str().is_some_and(|body| bodies.contains(body)) {
                        blocks.push(index);
                        warning = missing_plan;
                    }
                }
                "mesh.plan.apply" if params["plan"].as_str().is_some_and(|name| self.model.mesh_plan(name).is_none()) => {
                    missing_plan = params["plan"].as_str();
                }
                "mesh.clear" => {
                    for body in params["bodies"].as_array().into_iter().flatten().filter_map(Value::as_str) {
                        bodies.remove(body);
                    }
                }
                _ => {
                    if let Some((_, targets)) = crate::MESHERS.iter().find(|(id, _)| id == cmd)
                        && let Ok(replaced) = targets(self, params)
                    {
                        for body in replaced {
                            bodies.remove(body.as_str());
                        }
                    }
                }
            }
        }
        blocks.reverse();
        (blocks, warning)
    }

    /// Why the mesh no longer matches what steers it: seeds, partitions or the datums they cut
    /// by changed after the last mesher ran (the journal says what ran when). `None` when it
    /// matches, or no mesher made it.
    pub fn mesh_outdated(&self) -> Option<String> {
        let mesher = self.last_mesher_index()?;
        let (command, _) = self.journal.get(mesher)?;
        let mut changed = Vec::new();
        for (c, _) in self.journal.get(mesher + 1..).unwrap_or_default() {
            let what = match c.as_str() {
                "mesh.seed.edge" | "mesh.seed.face" | "mesh.seed.clear" => "Seeds",
                "mesh.size.global" | "mesh.size.global.clear" => "The global size",
                "mesh.size.set" | "mesh.size.clear" => "Local sizes",
                "mesh.size.growth" => "The size growth",
                "geometry.partition" | "geometry.partition.delete" | "geometry.partition.suppress" => "Partitions",
                "geometry.datum.edit" | "geometry.datum.suppress" => "Datum planes",
                _ => continue,
            };
            if !changed.contains(&what) {
                changed.push(what);
            }
        }
        let place = crate::requirement::command_place(command);
        let what = match changed.as_slice() {
            [] => return None,
            [one] => one.to_string(),
            [first @ .., last] => format!("{} and {}", first.join(", "), last.to_lowercase()),
        };
        Some(format!("{what} changed since this mesh was made — {place} to remesh"))
    }

    /// The last mesher run, as its journal entry with every bare number given the unit the
    /// journal reads it in, so running it again now means the same; `None` when no mesher ran.
    pub fn last_mesher(&self) -> Option<(String, Value)> {
        let (command, params) = self.journal.get(self.last_mesher_index()?)?;
        let params = match crate::find_command(command).and_then(|spec| spec.form) {
            Some(form) => crate::units::with_units(form, params, self.journal_reads(command)),
            None => params.clone(),
        };
        Some((command.clone(), params))
    }

    fn last_mesher_index(&self) -> Option<usize> {
        self.journal.iter().rposition(|(c, _)| crate::MESHERS.iter().any(|(m, _)| m == c))
    }
}

/// The checklist as JSON, with the next stage's command first for agents:
/// `{"next": {"stage", "command"} | null, "stages": [...]}`.
pub fn to_json(stages: &[StageState]) -> Value {
    let next = stages.iter().find(|s| matches!(s.status, Status::Next | Status::Blocked));
    json!({
        "next": next.map(|s| json!({"stage": s.stage, "command": s.command, "status": s.status, "detail": s.detail})),
        "stages": stages,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use Status::*;

    fn statuses(s: &Session) -> Vec<(Stage, Status)> {
        s.progress().into_iter().map(|st| (st.stage, st.status)).collect()
    }

    fn status(s: &Session, stage: Stage) -> Status {
        statuses(s).into_iter().find(|(st, _)| *st == stage).map(|(_, st)| st).unwrap()
    }

    /// The stage that provides `r`: the one whose command is `r`'s provider (a set or a reference
    /// point is provided by Sets' command, a material for the elements by Material's).
    fn provided_by(r: Requirement) -> Option<Stage> {
        Stage::ALL.into_iter().find(|st| st.requirement().provider() == r.provider())
    }

    /// The checklist's order is the commands' own: every stage comes after each stage its command
    /// requires (`model.section.create` needs a material and a set, so Sets precedes Section).
    #[test]
    fn every_stage_comes_after_what_its_command_requires() {
        for (at, stage) in Stage::ALL.into_iter().enumerate() {
            let command = stage.requirement().provider();
            let spec = crate::find_command(command).unwrap();
            for &r in spec.requires {
                let Some(needed) = provided_by(r) else { continue };
                let before = Stage::ALL.iter().position(|st| *st == needed).unwrap();
                assert!(before < at, "{stage:?} ({command}) needs {r:?} from {needed:?}, which comes after it in Stage::ALL");
            }
        }
    }

    #[test]
    fn empty_model_starts_with_geometry() {
        let s = Session::default();
        let p = s.progress();
        assert_eq!(p.len(), Stage::ALL.len());
        assert_eq!((p[0].stage, p[0].status, p[0].command), (Stage::Geometry, Next, "geometry.open"));
        assert_eq!(status(&s, Stage::Prepare), Optional);
        // Meshing needs a design; solving needs a mesh.
        assert_eq!(status(&s, Stage::Mesh), Blocked);
        assert!(p[2].detail.as_deref().is_some_and(|d| d.contains("an open design")));
        assert_eq!(status(&s, Stage::Material), Todo);
        assert_eq!(status(&s, Stage::Solve), Blocked);
        assert_eq!(statuses(&s).iter().filter(|(_, st)| *st == Next).count(), 1);
    }

    /// A design is pointed at the mesher, with or without a global size (the meshers have an
    /// automatic size); a global size changed after meshing outdates the mesh.
    #[test]
    fn a_design_asks_for_the_mesher_next() {
        let (mut s, _) = crate::cmd::datum::tests::plate();
        let mesh = |s: &Session| s.progress().into_iter().find(|st| st.stage == Stage::Mesh).map(|st| (st.status, st.command));
        assert_eq!(mesh(&s), Some((Next, "mesh.tet.generate")));
        s.execute("mesh.size.global", &json!({"size": 5})).unwrap();
        assert_eq!(mesh(&s), Some((Next, "mesh.tet.generate")));
        s.execute("mesh.tet.generate", &json!({"body": "Body1"})).unwrap();
        s.execute("mesh.size.global", &json!({"size": 4})).unwrap();
        assert_eq!(status(&s, Stage::Mesh), Outdated);
    }

    #[test]
    fn mesh_stage_ignores_cleared_and_replaced_blocks() {
        let mut s = Session::default();
        let corners = [[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0]];
        let block = json!({"body": "Plate", "kind": "quad4", "corners": corners, "divisions": [2, 1]});
        s.execute("mesh.block", &block).unwrap();
        s.execute("mesh.clear", &json!({"bodies": ["Plate"]})).unwrap();
        s.execute("mesh.block", &block).unwrap();
        let mesh = |s: &Session| s.progress().into_iter().find(|st| st.stage == Stage::Mesh).unwrap();
        let stage = mesh(&s);
        assert_eq!((stage.status, stage.command, stage.block_steps), (Done, "mesh.block", vec![2]));
        s.execute("mesh.planar", &json!({"polygon": [[0, 0], [2, 0], [2, 1], [0, 1]], "size": 0.5, "name": "Plate"})).unwrap();
        let stage = mesh(&s);
        assert_eq!((stage.status, stage.command), (Done, "mesh.quality"));
        assert!(stage.block_steps.is_empty());
    }

    #[test]
    fn mesh_stage_tracks_the_blocks_removed_by_partition_changes_and_implicit_clears() {
        let commands = json!({"commands": [
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Base"}}
        ]});
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        let steps = |s: &Session| s.progress().into_iter().find(|st| st.stage == Stage::Mesh).unwrap().block_steps;
        let block = |body: &str, x: i32| {
            json!({
                "body": body, "kind": "hex8", "divisions": [1,1,1],
                "corners": [[x,0,0],[x+5,0,0],[x+5,10,0],[x,10,0],[x,0,10],[x+5,0,10],[x+5,10,10],[x,10,10]]
            })
        };
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("geometry.datum", &json!({"name": "X", "by": {"type": "offset", "plane": "yz", "offset": 5}})).unwrap();
        let cut = json!({"name": "P", "datum": "X"});
        s.execute("geometry.partition", &cut).unwrap();
        s.execute("mesh.block", &block("Other", 20)).unwrap();
        s.execute("mesh.block", &block("Base/a", 0)).unwrap();
        s.execute("geometry.partition.delete", &json!({"name": "P"})).unwrap();
        s.execute("geometry.partition", &cut).unwrap();
        s.execute("mesh.block", &block("Base/a", 0)).unwrap();
        assert_eq!(steps(&s), [3, 7]);
        s.execute("edit.undo", &json!({"count": 3})).unwrap();
        assert_eq!(steps(&s), [3, 4]);
        s.execute("edit.redo", &json!({"count": 3})).unwrap();
        assert_eq!(steps(&s), [3, 7]);

        // A whole-body block left on a design that is already cut is stale.
        s.execute("mesh.block", &block("Base", 30)).unwrap();
        let reply = s.execute("mesh.clear", &json!({})).unwrap();
        assert_eq!(reply["replaced"][0]["body"], "Base");
        s.execute("mesh.block", &block("Base", 30)).unwrap();
        assert_eq!(steps(&s), [3, 7, 10]);
        let file = dir.path().join("blocks.fc");
        s.execute("file.save_as", &json!({"path": file})).unwrap();
        s.execute("file.open", &json!({"path": file})).unwrap();
        assert_eq!(steps(&s), [3, 7, 10]);
    }

    #[test]
    fn mesh_stage_forgets_blocks_before_a_new_model_but_not_a_kept_model() {
        let (_dir, path) = crate::tests::sample_design_file(&fieldcraft_geometry::sample::Plate::default());
        let mut s = Session::default();
        let block = json!({"body": "Plate", "kind": "quad4", "corners": [[0,0,0],[2,0,0],[2,1,0],[0,1,0]], "divisions": [2,1]});
        let steps = |s: &Session| s.progress().into_iter().find(|st| st.stage == Stage::Mesh).unwrap().block_steps;
        s.execute("mesh.block", &block).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(steps(&s), [0]);
        s.execute("geometry.open", &json!({"path": path, "model": "new"})).unwrap();
        s.execute("mesh.block", &block).unwrap();
        assert_eq!(steps(&s), [3]);
    }

    #[test]
    fn mesh_stage_warns_about_a_missing_plan_alongside_an_outdated_mesh() {
        let commands = json!({"commands": [
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Base"}}
        ]});
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        let mesh = |s: &Session| s.progress().into_iter().find(|st| st.stage == Stage::Mesh).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        s.execute("mesh.block", &json!({"body": "Base", "kind": "hex8", "corners": corners, "divisions": [1,1,1]})).unwrap();
        s.execute("mesh.plan", &json!({"body": "Base", "size": 5, "name": "Fine"})).unwrap();
        s.execute("mesh.plan.apply", &json!({"plan": "Fine"})).unwrap();
        assert!(mesh(&s).block_steps.is_empty());
        s.execute("mesh.plan.delete", &json!({"name": "Fine"})).unwrap();
        assert!(mesh(&s).block_steps.is_empty());
        // A file saved before replacements were recorded can only warn about the missing plan.
        s.mesh_replacements = Default::default();
        let stage = mesh(&s);
        assert_eq!(stage.status, Done);
        assert_eq!(stage.block_steps, [1]);
        let warning = stage.detail.unwrap();
        assert!(warning.contains("Mesh plan `Fine` is missing"), "{warning}");
        s.execute("mesh.size.global", &json!({"size": 4})).unwrap();
        let stage = mesh(&s);
        assert_eq!(stage.status, Outdated);
        let detail = stage.detail.unwrap();
        assert!(detail.contains(&warning) && detail.contains(&s.mesh_outdated().unwrap()), "{detail}");
        s.execute("mesh.clear", &json!({"bodies": ["Base"]})).unwrap();
        assert!(!mesh(&s).detail.unwrap_or_default().contains(&warning));
    }

    #[test]
    fn a_meshed_model_asks_for_its_material_next() {
        let mut s = Session::default();
        let cube = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        s.execute("mesh.block", &json!({"body": "B", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1]})).unwrap();
        assert_eq!(status(&s, Stage::Geometry), Done);
        assert_eq!(status(&s, Stage::Mesh), Done);
        assert_eq!(status(&s, Stage::Material), Next);
        assert_eq!(status(&s, Stage::Section), Blocked);
        assert_eq!(status(&s, Stage::Step), Todo);
    }

    #[test]
    fn a_defined_model_is_ready_to_solve_then_to_show_results() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        let before = statuses(&s);
        for (stage, st) in &before[..9] {
            assert!(matches!(st, Done | Optional), "{stage:?} {st:?}");
        }
        assert_eq!(status(&s, Stage::Solve), Next);
        assert_eq!(to_json(&s.progress())["next"]["command"], "solve.run");
        s.execute("solve.run", &json!({})).unwrap();
        // A solve shows its results.
        assert!(statuses(&s).iter().all(|(_, st)| matches!(st, Done | Optional)));
        assert!(to_json(&s.progress())["next"].is_null());
        s.execute("results.clear", &json!({})).unwrap();
        assert_eq!(status(&s, Stage::Solve), Done);
        assert_eq!((status(&s, Stage::Results), to_json(&s.progress())["next"]["command"].clone()), (Next, json!("results.contour")));
    }

    /// A model driven by a prescribed displacement (rubber-seal) needs no load: the checklist
    /// agrees with the model check and offers the solve next.
    #[test]
    fn a_displacement_driven_model_needs_no_load() {
        let mut s = Session::default();
        s.run_script(&crate::sample::rubber_seal()).unwrap();
        assert!(s.model.loads().is_empty());
        assert_eq!(status(&s, Stage::Loads), Optional);
        assert_eq!(status(&s, Stage::Solve), Next, "{:?}", s.progress());
    }

    /// A free body in transient dynamics (drop-test: no support, only gravity and the floor)
    /// needs no boundary condition, nor a load (impact): the checklist offers the solve next.
    #[test]
    fn a_free_body_in_explicit_dynamics_needs_no_boundary_condition() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "drop-test"})).unwrap();
        assert!(s.model.boundary_conditions().is_empty());
        assert_eq!(status(&s, Stage::BoundaryConditions), Optional);
        assert_eq!(status(&s, Stage::Solve), Next, "{:?}", s.progress());
        // impact: no support and no load, only an initial velocity onto a rigid wall.
        s.execute("file.sample", &json!({"name": "impact"})).unwrap();
        assert!(s.model.loads().is_empty() && s.model.boundary_conditions().is_empty());
        assert_eq!((status(&s, Stage::BoundaryConditions), status(&s, Stage::Loads)), (Optional, Optional));
        assert_eq!(status(&s, Stage::Solve), Next, "{:?}", s.progress());
    }

    /// A seed added after meshing marks the mesh out of date, until a remesh (#342).
    #[test]
    fn a_seed_after_the_mesh_marks_it_outdated() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "bracket-hex"})).unwrap();
        assert_eq!(status(&s, Stage::Mesh), Done);
        let edge = json!({"body": "Bracket.17", "edge": "F17:section|F2:side:l1"});
        s.execute("mesh.seed.edge", &json!({"edges": [edge], "count": 6})).unwrap();
        assert_eq!(status(&s, Stage::Mesh), Outdated);
        let why = s.mesh_outdated().unwrap();
        assert!(why.starts_with("Seeds changed since this mesh was made — Mesh › "), "{why}");
        let v = s.execute("model.check", &json!({})).unwrap();
        assert!(v.to_string().contains("Seeds changed since this mesh was made"), "{v}");
    }

    /// A local size after the mesh marks it outdated too, and the last mesher runs again as it ran.
    #[test]
    fn a_local_size_after_the_mesh_marks_it_outdated_and_the_mesher_reruns() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        assert!(s.mesh_outdated().is_none());
        s.execute("mesh.size.set", &json!({"name": "Fine", "size": 2.5, "bodies": ["Beam"]})).unwrap();
        let why = s.mesh_outdated().unwrap();
        assert!(why.starts_with("Local sizes changed since this mesh was made"), "{why}");
        let (command, params) = s.last_mesher().unwrap();
        assert_eq!(command, "mesh.hex.sweep");
        s.execute(&command, &params).unwrap();
        assert!(s.mesh_outdated().is_none());
    }

    #[test]
    fn model_check_returns_the_checklist() {
        let mut s = Session::default();
        let v = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(v["progress"]["next"]["command"], "geometry.open");
        assert_eq!(v["progress"]["stages"].as_array().map(Vec::len), Some(Stage::ALL.len()));
    }
}
