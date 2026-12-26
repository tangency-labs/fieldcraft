//! Where the model is in the analysis workflow: the setup checklist ([`Session::progress`]).
//!
//! The stages run geometry, preparation, mesh, material, sets, section, boundary conditions,
//! loads, step, solve, results: each comes after every stage whose command provides what its own
//! command requires (a section needs a material and a set). Each has whether it is done, the
//! next one to do, still to do, blocked (its command cannot run yet) or optional, and the command
//! that provides it. It is a guide, never a gate: a script can define things in any order, and
//! [`crate::requirement`] still decides what each command needs.
//!
//! A fluid model (a lattice Boltzmann domain, and no step but fluid ones) has its own stages:
//! geometry, material, fluid domain, inlets and outlets, heat sources, step, solve, results. Its
//! flow and heat are done when the model check's fluid setup warnings have nothing to say.
//!
//! Each stage is a [`Requirement`] check (a count), and Solve also reads the model check's first
//! error, so the whole list costs one [`fieldcraft_model::Model::check`]: the desktop reads it
//! once per model change, and `model.check` returns it as `progress`.

use std::collections::BTreeMap;

use fieldcraft_model::{FluidDomain, Procedure, Severity};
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
    /// A fluid model's box of cells ([`Stage::FLUID`]).
    FluidDomain,
    /// The bodies in that box that are solid, and what they conduct heat with.
    Solids,
    /// What moves its fluid, and where that enters and leaves.
    Flow,
    /// What heats or cools it, when its domain has heat.
    Heat,
    Step,
    Solve,
    Results,
}

impl Stage {
    /// The stages of a model of solids, or one not started.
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

    /// The stages of a fluid model.
    pub const FLUID: [Stage; 9] =
        [Stage::Geometry, Stage::Material, Stage::FluidDomain, Stage::Solids, Stage::Flow, Stage::Heat, Stage::Step, Stage::Solve, Stage::Results];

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
            Stage::FluidDomain => "Fluid domain",
            Stage::Solids => "Solid bodies",
            Stage::Flow => "Inlets & outlets",
            Stage::Heat => "Heat sources",
            Stage::Step => "Step",
            Stage::Solve => "Solve",
            Stage::Results => "Results",
        }
    }

    /// The command it starts.
    fn command(self) -> &'static str {
        match self {
            Stage::Solids => "model.fluid_domain.solid",
            Stage::Flow => "model.fluid_domain.boundary",
            Stage::Heat => "model.fluid_domain.thermal_boundary",
            _ => self.requirement().provider(),
        }
    }

    /// The command it starts for these domains (the one its warning names, else all): the heat comes from the
    /// conducting solids' power when there are some and none has any yet.
    fn command_for<'a>(self, domains: impl Iterator<Item = &'a FluidDomain>) -> &'static str {
        if self != Stage::Heat {
            return self.command();
        }
        let (mut solids, mut heated) = (0usize, false);
        for d in domains {
            // A flux on a face that takes none is what is warned of first, and is the face's to change.
            if d.misplaced_fluxes().next().is_some() {
                return self.command();
            }
            solids += d.solids().count();
            heated |= d.solids().any(|s| s.power != 0.0);
        }
        if solids > 0 && !heated { "model.fluid_domain.power" } else { self.command() }
    }

    /// Where `command` is on the toolbar ("Properties › Material").
    fn place(command: &str) -> String {
        crate::catalogue::entry_of(command).map_or_else(|| command.to_string(), |e| format!("{} › {}", e.tab.label(), e.label))
    }

    /// What it checks (a fluid model's flow and heat also ask the domain what they miss).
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
            Stage::FluidDomain | Stage::Solids | Stage::Flow | Stage::Heat => Requirement::FluidDomain,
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
    /// Why it is blocked (what its command misses, or the model check's first error), what a fluid
    /// model's flow or heat still misses, or how many cells its domain has.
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
        let domains = m.fluid_domains();
        let fluid = !domains.is_empty()
            && m.steps().iter().all(|st| st.procedure.fluid_domain().is_some())
            && (m.elements().is_empty() || !m.steps().is_empty());
        let stages: &[Stage] = if fluid { &Stage::FLUID } else { &Stage::ALL };
        let has_heat = domains.values().any(|d| d.thermal.is_some());
        // A domain whose step has a current result: an edit since asks again.
        let solved = |domain: &str| {
            m.steps().iter().any(|st| st.procedure.fluid_domain() == Some(domain) && matches!(self.latest_result(&st.name), Some((_, true))))
        };
        let mut next_given = false;
        stages
            .iter()
            .map(|&stage| {
                let r = stage.requirement();
                // What a domain's flow or heat still misses: once solved, it was meant.
                let warned = match stage {
                    Stage::Flow | Stage::Heat => domains.iter().filter(|(name, _)| !solved(name)).find_map(|(name, d)| {
                        let said = if stage == Stage::Flow { d.flow_warnings() } else { d.heat_warnings() };
                        said.into_iter().next().map(|w| (d, format!("{name}: {w}")))
                    }),
                    _ => None,
                };
                let (warned, missing) = warned.unzip();
                // The form starts at a static step, which a fluid model has no use for.
                let missing = if fluid && stage == Stage::Step {
                    Some("a fluid model takes a step of the `fluid` procedure, on its domain".to_string())
                } else {
                    missing
                };
                let done = match stage {
                    Stage::Geometry => r.met(self) || analysable,
                    Stage::Solids => domains.values().any(|d| !d.obstacles.is_empty()),
                    Stage::Flow => missing.is_none(),
                    Stage::Heat => has_heat && missing.is_none(),
                    _ => r.met(self),
                };
                let optional = match stage {
                    Stage::Geometry => fluid,
                    Stage::Heat => !has_heat,
                    Stage::Prepare | Stage::Solids => true,
                    Stage::Material | Stage::Section => elementless,
                    Stage::BoundaryConditions => dynamic_only,
                    Stage::Loads => modal_only || driven || dynamic_only,
                    _ => false,
                };
                let command = match warned {
                    Some(d) => stage.command_for(std::iter::once(d)),
                    None => stage.command_for(domains.values()),
                };
                let blocked = match crate::find_command(command).map(|spec| self.availability(spec)) {
                    Some(Err(u)) => Some(u.lines()),
                    _ if stage == Stage::Solve => first_error.clone(),
                    _ => None,
                };
                let outdated = if done && stage == Stage::Mesh { self.mesh_outdated() } else { None };
                let (status, detail) = if let Some(why) = outdated {
                    (Status::Outdated, Some(why))
                } else if done {
                    (Status::Done, (stage == Stage::FluidDomain).then(|| cells_of(domains)).flatten())
                } else if optional {
                    (Status::Optional, None)
                } else if blocked.is_some() {
                    next_given = true;
                    (Status::Blocked, blocked)
                } else if next_given {
                    (Status::Todo, missing)
                } else {
                    next_given = true;
                    (Status::Next, missing)
                };
                StageState { stage, label: stage.label(), status, command, place: Stage::place(command), detail }
            })
            .collect()
    }
}

/// How many cells the domains' boxes have, without refinement: what a solve's cost grows with.
fn cells_of(domains: &BTreeMap<String, FluidDomain>) -> Option<String> {
    // Sixteen boxes of the largest size overflow the sum: no count is better than a wrong one.
    let total = domains.values().try_fold(0u64, |sum, d| sum.checked_add(d.cells().ok()?.iter().try_fold(1u64, |n, c| n.checked_mul(*c))?))?;
    Some(format!("{total} cells"))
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

    /// A fluid model has its own stages, each naming what it misses, and never asks for supports,
    /// loads or sections.
    #[test]
    fn a_fluid_model_is_led_through_its_own_stages() {
        for (at, stage) in Stage::FLUID.into_iter().enumerate() {
            let spec = crate::find_command(stage.command()).unwrap();
            for &r in spec.requires {
                let needed = Stage::FLUID.iter().position(|st| st.command() == r.provider());
                assert!(needed.is_none_or(|before| before < at), "{stage:?} needs {r:?}");
            }
        }
        let mut s = Session::default();
        let run = |s: &mut Session, command: &str, params: Value| s.execute(command, &params).unwrap();
        run(&mut s, "model.units", json!({"system": "m-kg-s-N-Pa"}));
        run(&mut s, "model.material.create", json!({"name": "Oil", "density": 1000, "fluid": {"type": "newtonian", "viscosity": 1}}));
        assert_eq!(s.progress().len(), Stage::ALL.len(), "no domain yet: the usual stages");
        let duct = json!({"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [2, 1, 0.5], "spacing": 0.125});
        run(&mut s, "model.fluid_domain.create", duct);
        let at = |s: &Session, stage: Stage| s.progress().into_iter().find(|st| st.stage == stage).unwrap();
        assert_eq!(
            statuses(&s),
            [
                (Stage::Geometry, Optional),
                (Stage::Material, Done),
                (Stage::FluidDomain, Done),
                (Stage::Solids, Optional),
                (Stage::Flow, Next),
                (Stage::Heat, Optional),
                (Stage::Step, Todo),
                (Stage::Solve, Blocked),
                (Stage::Results, Blocked),
            ]
        );
        assert_eq!(at(&s, Stage::FluidDomain).detail.as_deref(), Some("512 cells"));
        assert!(at(&s, Stage::Flow).detail.is_some_and(|d| d.starts_with("Duct: nothing moves the fluid")));

        let boundary = |at: &str, condition: Value| json!({"domain": "Duct", "at": at, "condition": condition});
        run(&mut s, "model.fluid_domain.boundary", boundary("x_min", json!({"type": "velocity", "velocity": [0.1, 0, 0]})));
        let flow = at(&s, Stage::Flow);
        assert!(flow.status == Next && flow.detail.is_some_and(|d| d.contains("can't leave")));
        run(&mut s, "model.fluid_domain.boundary", boundary("x_max", json!({"type": "pressure", "pressure": 0})));
        assert_eq!((at(&s, Stage::Flow).status, at(&s, Stage::Step).status), (Done, Next));
        assert!(at(&s, Stage::Step).detail.is_some_and(|d| d.contains("`fluid` procedure")));

        run(&mut s, "model.step.create", json!({"name": "Flow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 10, "frames": 1}}));
        assert_eq!(at(&s, Stage::Solve).status, Next);
        assert_eq!(s.progress().len(), Stage::FLUID.len());
    }

    /// The setup's own commands, one stage after the other, make the model that one `create` with everything makes; the
    /// check names what is missing on the way (#840).
    #[test]
    fn the_guided_setup_makes_the_model_of_one_command() {
        let materials = |s: &mut Session| {
            s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
            let heat = json!({"conductivity": 10, "specific_heat": 1000});
            let oil = json!({"name": "Oil", "density": 1000, "fluid": {"type": "newtonian", "viscosity": 1}, "thermal": heat});
            s.execute("model.material.create", &oil).unwrap();
            s.execute("model.material.create", &json!({"name": "Silicon", "density": 2330, "thermal": heat})).unwrap();
        };
        let step = json!({"name": "Run", "procedure": {"type": "fluid", "domain": "Duct", "steps": 10, "frames": 1}});
        let (mut guided, mut whole) = (Session::default(), Session::default());
        materials(&mut guided);
        materials(&mut whole);
        let next = |s: &Session| s.progress().into_iter().find(|st| st.status == Next).map(|st| (st.stage, st.command));
        let run = |s: &mut Session, command: &str, mut params: Value| {
            params["domain"] = json!("Duct");
            s.execute(command, &params).unwrap()
        };
        let duct = json!({"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [2, 1, 0.5], "spacing": 0.125});
        guided.execute("model.fluid_domain.create", &duct).unwrap();
        run(&mut guided, "model.fluid_domain.solid", json!({"body": "Die", "material": "Silicon"}));
        assert_eq!(next(&guided), Some((Stage::Flow, "model.fluid_domain.boundary")));
        let r = run(&mut guided, "model.fluid_domain.flow_rate", json!({"face": "x_min", "volume_flow": 0.05}));
        assert!((r["velocity"][0].as_f64().unwrap() - 0.1).abs() < 1e-12, "{r}");
        run(&mut guided, "model.fluid_domain.boundary", json!({"at": "x_max", "condition": {"type": "pressure", "pressure": 0}}));
        assert_eq!(next(&guided), Some((Stage::Heat, "model.fluid_domain.power")), "an unpowered solid is still to do");
        run(&mut guided, "model.fluid_domain.power", json!({"body": "Die", "power": 5}));
        assert_eq!(next(&guided).map(|n| n.0), Some(Stage::Step), "{:?}", guided.progress());
        guided.execute("model.step.create", &step).unwrap();

        let mut all = duct;
        all["obstacles"] = json!(["Die"]);
        all["faces"] = json!({"x_min": {"type": "velocity", "velocity": [0.1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}});
        all["thermal"] = json!({"solids": [{"body": "Die", "material": "Silicon", "power": 5}]});
        whole.execute("model.fluid_domain.create", &all).unwrap();
        whole.execute("model.step.create", &step).unwrap();
        let domain = |s: &Session| s.model.fluid_domain("Duct").cloned().unwrap();
        assert_eq!(domain(&guided), domain(&whole));
        assert_eq!(guided.model.steps(), whole.model.steps());
    }

    /// A fluid sample is an example to start from: every stage is done and only the solve is left.
    #[test]
    fn a_fluid_sample_starts_the_guide_at_solve() {
        for name in ["flow-past", "heated-flow", "cooling-heat-sink", "cooling-enclosure"] {
            let mut s = Session::default();
            s.execute("file.sample", &json!({"name": name})).unwrap();
            let stages = s.progress();
            assert_eq!(stages.iter().map(|st| st.stage).collect::<Vec<_>>(), Stage::FLUID, "{name}");
            let next = stages.iter().find(|st| !matches!(st.status, Done | Optional)).unwrap();
            assert_eq!((next.stage, next.status), (Stage::Solve, Next), "{name}: {stages:?}");
        }
    }

    /// The heat stage starts with the power of a domain's solids while none has any, then with its faces.
    #[test]
    fn unpowered_solids_are_given_their_power_first() {
        let mut d: FluidDomain = serde_json::from_value(json!({"material": "Air", "min": [0, 0, 0], "max": [1, 1, 1], "spacing": 0.1})).unwrap();
        let command = |d: &FluidDomain| Stage::Heat.command_for(std::iter::once(d));
        assert_eq!(command(&d), "model.fluid_domain.thermal_boundary");
        let solid = |power: f64| json!({"body": "Die", "material": "Silicon", "power": power});
        d.thermal = Some(serde_json::from_value(json!({"initial_temperature": 293.15, "solids": [solid(0.0), solid(0.0)]})).unwrap());
        assert_eq!(command(&d), "model.fluid_domain.power");
        assert_eq!(Stage::Flow.command_for(std::iter::once(&d)), "model.fluid_domain.boundary");
        assert!(crate::find_command(command(&d)).is_some());
        assert_eq!(Stage::place(command(&d)), Stage::place("model.fluid_domain.boundary"));
        d.thermal = Some(serde_json::from_value(json!({"initial_temperature": 293.15, "solids": [solid(0.0), solid(5.0)]})).unwrap());
        assert_eq!(command(&d), "model.fluid_domain.thermal_boundary");
        // A flux on an inlet is warned of first, and no power removes it.
        d.thermal = Some(
            serde_json::from_value(json!({"initial_temperature": 293.15, "solids": [solid(0.0)], "faces": {"x_min": {"type": "flux", "value": 0}}}))
                .unwrap(),
        );
        d.faces.x_min = serde_json::from_value(json!({"type": "velocity", "velocity": [1, 0, 0]})).unwrap();
        assert!(d.heat_warnings()[0].contains("x_min"));
        assert_eq!(command(&d), "model.fluid_domain.thermal_boundary");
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
}
