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
    /// Where that command is on the toolbar ("Properties › Material").
    pub place: String,
    /// Why it is blocked: what its command misses, or the model check's first error.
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
                let command = r.provider();
                let blocked = match crate::find_command(command).map(|spec| self.availability(spec)) {
                    Some(Err(u)) => Some(u.lines()),
                    _ if stage == Stage::Solve => first_error.clone(),
                    _ => None,
                };
                let outdated = if done && stage == Stage::Mesh {
                    let old = || (!self.model.old_meshes().is_empty()).then(|| "The design changed since this mesh was made".to_string());
                    self.mesh_outdated().or_else(old)
                } else {
                    None
                };
                let (status, detail) = if let Some(why) = outdated {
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
                StageState { stage, label: stage.label(), status, command, place: r.place(), detail }
            })
            .collect()
    }
}

impl Session {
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
        let place = crate::catalogue::entry_of(command).map_or_else(|| command.clone(), |e| format!("{} › {}", e.tab.label(), e.label));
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
    use fieldcraft_model::OldMesh;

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

    /// A CAD file changed and opened again: the mesh stays, and a solve on it is of the old shape. The check
    /// and every solve say so until the mesh is made again, also after the model was saved and opened
    /// meanwhile; a body that is gone is named until its mesh is. Opening the same file unchanged, and a
    /// block of its own beside the design, are nothing to say.
    #[test]
    fn a_mesh_of_an_earlier_design_is_said_until_it_is_made_again() {
        let design = |length: f64, second: bool| {
            let mut commands = vec![
                json!({"command": "solid.box", "params": {"body_name": "Plate", "corner": [0, 0, 0], "length": length, "width": 20, "height": 10}}),
            ];
            if second {
                commands.push(json!({"command": "solid.box", "params": {"body_name": "Block", "corner": [200, 0, 0], "length": 20, "width": 20, "height": 10, "operation": "new_body"}}));
            }
            fieldcraft_geometry::script_design(&json!({"commands": commands}).to_string()).unwrap()
        };
        let (dir, path) = crate::tests::design_file(&design(50.0, true));
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let open = |s: &mut Session| s.execute("geometry.open", &json!({"path": path})).unwrap();
        let mesh = |s: &mut Session, body: &str| s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        open(&mut s);
        mesh(&mut s, "Plate");
        mesh(&mut s, "Block");
        s.run_script(&json!([
            {"command": "mesh.block", "params": {"body": "Own", "kind": "hex8", "corners": [[0, 0, 100], [10, 0, 100], [10, 10, 100], [0, 10, 100], [0, 0, 110], [10, 0, 110], [10, 10, 110], [0, 10, 110]], "divisions": [1, 1, 1]}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Plate"}, {"body": "Block"}, {"body": "Own"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "s", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.spring.create", "params": {"name": "bed", "type": "spring", "stiffness": 1000, "first": {"set": "all"}, "direction": {"dof": 3}}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "displacement", "target": {"set": "all"}, "values": [0, 0, null, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "g", "type": "gravity", "acceleration": [0, 0, -9810]}},
            {"command": "model.step.create", "params": {"name": "S", "procedure": {"type": "static"}, "boundary_conditions": ["fix"], "loads": ["g"]}},
        ]))
        .unwrap();
        // The bodies the check says have an old mesh, and those it says are gone; a solve says the same.
        let said = |s: &mut Session| {
            let check = s.execute("model.check", &json!({})).unwrap()["diagnostics"].to_string();
            let solve = s.execute("solve.static", &json!({"step": "S"})).unwrap()["warnings"].to_string();
            let run = s.execute("solve.run", &json!({})).unwrap().to_string();
            assert!(!check.contains("`Own`"), "{check}");
            let of = |text: &str, what: &str| {
                let at = text.find(what).map_or("", |i| text[..i].rsplit("the mesh of ").next().unwrap());
                ["Plate", "Block"].into_iter().filter(|b| at.contains(&format!("`{b}`"))).collect::<Vec<_>>().join(" ")
            };
            let old = |text: &str| of(text, " is of an earlier design") + of(text, " was made before the design's file changed").as_str();
            let both = |text: &str| (old(text), of(text, " is of a body the open design no longer has"));
            assert_eq!(both(&check), both(&solve), "{check} {solve}");
            assert_eq!(both(&check), both(&run), "{check} {run}");
            both(&check)
        };
        let is = |old: &str, gone: &str| (old.to_string(), gone.to_string());
        assert_eq!(said(&mut s), is("", ""));
        open(&mut s);
        assert_eq!(said(&mut s), is("", ""), "the same file, unchanged");
        // The plate longer, the block as it was: said of the plate until it is meshed again; undoing the
        // opening takes it back.
        std::fs::write(&path, design(60.0, true)).unwrap();
        open(&mut s);
        assert_eq!(said(&mut s), is("Plate", ""));
        assert_eq!(
            s.execute("model.check", &json!({})).unwrap()["progress"]["stages"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|x| x["status"] == "outdated")
                .count(),
            1
        );
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(said(&mut s), is("", ""));
        s.execute("edit.redo", &json!({})).unwrap();
        mesh(&mut s, "Plate");
        assert_eq!(said(&mut s), is("", ""));
        // Changed while the model was closed: which body did is not known, so it is said of both, kept with
        // the model, and the model is one to save.
        let file = dir.path().join("m.fc");
        s.execute("file.save", &json!({"path": file})).unwrap();
        std::fs::write(&path, design(70.0, true)).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": file})).unwrap();
        assert!(t.is_dirty(), "opening marked it");
        assert_eq!(t.model.old_meshes(), [("Block", OldMesh::FileChanged), ("Plate", OldMesh::FileChanged)].into());
        assert_eq!(said(&mut t), is("Plate Block", ""));
        t.execute("file.save", &json!({"path": file})).unwrap();
        let mut u = Session::default();
        u.execute("file.open", &json!({"path": file})).unwrap();
        assert_eq!(said(&mut u), is("Plate Block", ""), "saved and opened once more");
        // Without the block: its mesh is named until it is removed, whatever else is meshed.
        std::fs::write(&path, design(70.0, false)).unwrap();
        open(&mut u);
        assert_eq!(said(&mut u), is("Plate", "Block"));
        mesh(&mut u, "Plate");
        assert_eq!(said(&mut u), is("", "Block"));
        // Its mirror image is of no body of the design either.
        u.execute("mesh.mirror", &json!({"plane": {"point": [0, 0, 0], "normal": [1, 0, 0]}, "bodies": ["Block"]})).unwrap();
        assert_eq!(u.model.old_meshes(), [("Block", OldMesh::Gone), ("Block/mirror", OldMesh::Gone)].into());
        let check = u.execute("model.check", &json!({})).unwrap()["diagnostics"].to_string();
        assert!(check.contains(r#"mesh.clear with \"bodies\": [\"Block\", \"Block/mirror\"]"#), "{check}");
        u.execute("edit.undo", &json!({})).unwrap();
        u.execute("model.set.edit", &json!({"name": "all", "geometry": [{"body": "Plate"}, {"body": "Own"}]})).unwrap();
        u.execute("mesh.clear", &json!({"bodies": ["Block"]})).unwrap();
        assert_eq!(said(&mut u), is("", ""));
        // A mirror image of an old mesh is as old; a mesh read from a file is of no design.
        std::fs::write(&path, design(80.0, false)).unwrap();
        open(&mut u);
        u.execute("mesh.mirror", &json!({"plane": {"point": [0, 0, 0], "normal": [1, 0, 0]}, "bodies": ["Plate"]})).unwrap();
        let check = u.execute("model.check", &json!({})).unwrap()["diagnostics"].to_string();
        let old = "the mesh of `Plate`, `Plate/mirror` is of an earlier design";
        assert!(check.contains(old), "{check}");
        std::fs::write(&path, design(85.0, false)).unwrap();
        open(&mut u);
        let check = u.execute("model.check", &json!({})).unwrap()["diagnostics"].to_string();
        assert!(check.contains(old), "after one more change: {check}");
        // The model opened without its design, which then comes back changed: the block of its own stays out.
        u.execute("file.save", &json!({"path": file.with_extension("two.fc")})).unwrap();
        std::fs::remove_file(&path).unwrap();
        let mut w = Session::default();
        w.execute("file.open", &json!({"path": file})).unwrap();
        assert!(w.design.is_none());
        std::fs::write(&path, design(90.0, false)).unwrap();
        open(&mut w);
        assert_eq!(said(&mut w), is("Plate", "Block"));
        // Taken out while the model was closed: a mesher named it, so it was the design's.
        let mut v = Session::default();
        v.execute("file.open", &json!({"path": file})).unwrap();
        assert_eq!(said(&mut v), is("Plate", "Block"));
        // Its elements removed one by one: nothing is left to say of it.
        for label in v.model.body_mesh("Block").elements {
            v.execute("mesh.element.remove", &json!({"label": label})).unwrap();
        }
        assert_eq!(v.model.old_meshes(), [("Plate", OldMesh::FileChanged)].into());
    }

    /// What a saved model's journal shows of where a body came from.
    #[test]
    fn a_journal_shows_which_bodies_were_the_designs() {
        let of = |journal: Value, body: &str| {
            let journal: Vec<(String, Value)> = serde_json::from_value(journal).unwrap();
            crate::cmd::replace::meshed_from_design(&journal, body)
        };
        assert!(of(json!([["mesh.tet.generate", {"body": "A"}]]), "A"));
        assert!(!of(json!([["mesh.tet.generate", {"body": "A"}]]), "B"));
        assert!(of(json!([["mesh.shell", {"size": 1}]]), "A"), "every body");
        assert!(!of(json!([["mesh.shell", {"size": 1}], ["mesh.block", {"body": "A"}]]), "A"));
        assert!(!of(json!([["mesh.hex.generate", {}], ["mesh.mirror", {"plane": "yz"}]]), "A mirror"));
        assert!(of(json!([["mesh.import.orphan", {}], ["mesh.cells", {"bodies": ["A", "B"]}]]), "B"));
        assert!(!of(json!([["mesh.size.set", {"name": "A"}], ["mesh.plan", {"body": "A"}]]), "A"));
        assert!(!of(json!([]), "A"));
        assert!(of(json!([["mesh.planar", {"body": "A", "face": "F1:+z"}]]), "A"));
        assert!(!of(json!([["mesh.planar", {"body": "A", "polygon": [[0, 0], [1, 0], [0, 1]]}]]), "A"));
        let again = json!([["mesh.tet.generate", {"body": "A"}], ["mesh.clear", {"bodies": ["A"]}], ["mesh.block", {"body": "A"}]]);
        assert!(!of(again, "A"), "made anew by another command");
        assert!(of(json!([["mesh.tet.generate", {"body": "A"}], ["mesh.mirror", {"bodies": ["A"]}]]), "A"), "what is copied stays");
        assert!(!of(json!([["mesh.tet.generate", {"body": "A"}], ["mesh.mirror", {"bodies": ["B"], "as": {"B": "A"}}]]), "A"));
        assert!(!of(json!([["mesh.block", {"body": "A"}], ["mesh.plan.apply", {"name": "A"}]]), "A"), "a plan's name");
        let new =
            |then: Value| json!([["mesh.tet.generate", {"body": "A"}], ["mesh.block", {"body": "B"}], ["geometry.open", {"model": "new"}], then]);
        assert!(!of(new(json!(["mesh.seed.list", {}])), "A"), "of the model before");
        assert!(of(new(json!(["mesh.tet.generate", {}])), "C"));
    }
}
