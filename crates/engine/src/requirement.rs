//! What a command needs in the session before it can run: its [`Requirement`]s.
//!
//! Each [`crate::CommandSpec`] lists its requirements (`requires`) next to its id. A requirement
//! is something the command cannot run without — an open design to mesh, a material to give
//! plasticity to, a result to contour — never a workflow order: a script that builds a model step
//! by step meets each command's requirements as it goes.
//!
//! [`Session::execute`] checks them before running a command, so a command whose requirement is
//! missing fails at once, with no partial work, naming each missing piece and the toolbar entry
//! that provides it ([`Unavailable`]). The desktop UI reads the same check
//! ([`Session::availability`]) to grey the ribbon buttons, the command search and Solve, with the
//! same text as their tooltip. Every check is a count or a few comparisons, cheap enough to run
//! for every button on every frame.

use serde::Serialize;

use crate::{CommandSpec, Session, catalogue};

/// Something a command needs in the session.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Requirement {
    /// An open SolidCraft design (`geometry.open`).
    Design,
    /// Geometry to mesh: an open design or an imported surface.
    Geometry,
    /// A datum plane, axis or point.
    Datum,
    /// A datum plane (what a partition cuts by).
    DatumPlane,
    DatumAxis,
    DatumPoint,
    /// A partition of the design.
    Partition,
    /// A face merge.
    FaceMerge,
    /// A stitch.
    Stitch,
    /// A face split.
    FaceSplit,
    /// A defeature.
    Defeature,
    /// A midsurface.
    Midsurface,
    /// An edge seed.
    Seed,
    /// A size control.
    SizeControl,
    /// The model's element size (`mesh.size.global`).
    GlobalSize,
    /// A saved mesh plan.
    MeshPlan,
    /// A relaxation field kept by `mesh.node.relax`.
    Relaxation,
    /// At least one mesh node.
    Nodes,
    /// At least one element.
    Mesh,
    /// Something to analyse: elements, point masses or springs, or only fluid steps (whose
    /// domains carry their own grid) — the model check's first rule.
    Analysable,
    /// A material for the elements: met when there is a material or no element.
    ElementMaterial,
    /// A section for the elements: met when there is a section or no element.
    ElementSection,
    Set,
    /// A set or a reference point (what boundary conditions, masses and springs act on).
    Target,
    Material,
    Section,
    ReferencePoint,
    Coupling,
    Contact,
    Tie,
    Bond,
    Mass,
    Spring,
    Connector,
    BoundaryCondition,
    Load,
    /// An amplitude.
    Amplitude,
    FluidDomain,
    /// A fluid domain or a finite-volume fluid region: the model has a fluid to analyse.
    FluidAnalysis,
    /// A finite-volume fluid region.
    FluidRegion,
    /// An initial field.
    InitialField,
    Step,
    /// A linear static step, which a load combination may add.
    LinearStaticStep,
    /// A load combination.
    Combination,
    /// No static step that activates none of the model's boundary conditions and loads
    /// ([`fieldcraft_model::Model::idle_steps`]).
    ActiveStep,
    /// A solved step's result (current or stale).
    Result,
    /// A grid or time series imported from VTU.
    ExternalResults,
    /// A native result or the visible imported time series.
    AnimationSource,
    /// Results on the display.
    ResultsShown,
    /// A flow result (a fluid step's): what slices, flow on surfaces, streamlines and flow
    /// measurements draw.
    FluidResult,
    /// A solved finite-volume fluid step.
    FluidFvResult,
    /// A solved fluid step of either solver (lattice Boltzmann or finite volume).
    FlowResult,
    /// Modes to show (a frequency, buckling or cavity step's).
    ModalResult,
    /// A displacement field to deform the shape by (static, frequency or explicit steps).
    DisplacementResult,
    /// Stresses and reactions (static or explicit steps).
    StressResult,
    /// A solved linear static step (stresses to linearise through a section).
    LinearStaticResult,
    /// A saved view.
    SavedView,
    /// A render.
    Render,
}

use crate::results::Kind;

/// Whether some solved step is of a kind `fits` accepts (the results tools take a `step`, so the
/// step shown does not decide).
fn solved_kinds(s: &Session, fits: impl Fn(&Kind<'_>) -> bool) -> bool {
    s.result_steps().filter_map(|(name, _)| s.latest_result(name)).any(|(r, _)| fits(&r.kind()))
}

impl Requirement {
    /// Whether a result of kind `k` satisfies it; `None` for a requirement that is not about a
    /// result's kind.
    pub fn fits(self, k: &Kind<'_>) -> Option<bool> {
        Some(match self {
            Requirement::FluidResult => matches!(k, Kind::Fluid(_)),
            Requirement::FluidFvResult => matches!(k, Kind::FluidFv(_)),
            Requirement::FlowResult => matches!(k, Kind::Fluid(_) | Kind::FluidFv(_)),
            Requirement::ModalResult => matches!(k, Kind::Frequency(_) | Kind::Buckling(_) | Kind::Cavity(_)),
            Requirement::DisplacementResult => matches!(k, Kind::Static(_) | Kind::Frequency(_) | Kind::Explicit(_) | Kind::Harmonic(_)),
            Requirement::StressResult => matches!(k, Kind::Static(_) | Kind::Explicit(_)),
            Requirement::LinearStaticResult => matches!(k, Kind::Static(r) if r.nonlinear.is_none()),
            // A lattice domain's results (OpenFOAM's read onto its lattice) belong with lattice results only.
            Requirement::FluidDomain => matches!(k, Kind::Fluid(_)),
            Requirement::AnimationSource => k.animates(),
            _ => return None,
        })
    }

    /// Whether the session meets it.
    pub fn met(self, s: &Session) -> bool {
        let m = &s.model;
        let has_elements = !m.elements().is_empty();
        match self {
            Requirement::Design => s.design.is_some(),
            Requirement::Geometry => s.design.is_some() || !s.surfaces.is_empty(),
            Requirement::Datum => !m.datums().is_empty(),
            Requirement::DatumPlane => m.datums().values().any(|d| d.plane().is_some()),
            Requirement::DatumAxis => m.datums().values().any(|d| d.axis().is_some()),
            Requirement::DatumPoint => m.datums().values().any(|d| d.point().is_some()),
            Requirement::Partition => !m.partitions().is_empty(),
            Requirement::FaceMerge => !m.face_merges().is_empty(),
            Requirement::Stitch => !m.stitches().is_empty(),
            Requirement::FaceSplit => !m.face_splits().is_empty(),
            Requirement::Defeature => !m.defeatures().is_empty(),
            Requirement::Midsurface => !m.midsurfaces().is_empty(),
            Requirement::Seed => !m.seeds().is_empty(),
            Requirement::SizeControl => !m.size_controls().is_empty(),
            Requirement::GlobalSize => m.global_size().is_some(),
            Requirement::MeshPlan => !m.mesh_plans().is_empty(),
            Requirement::Relaxation => !m.relaxations().is_empty(),
            Requirement::Nodes => !m.nodes().is_empty(),
            Requirement::Mesh => has_elements,
            Requirement::Analysable => {
                has_elements
                    || !m.masses().is_empty()
                    || !m.springs().is_empty()
                    || !m.connectors().is_empty()
                    || (!m.steps().is_empty() && m.steps().iter().all(|st| st.procedure.fluid_domain().is_some()))
            }
            Requirement::ElementMaterial => !has_elements || !m.materials().is_empty(),
            Requirement::ElementSection => !has_elements || !m.sections().is_empty(),
            Requirement::Set => !m.sets().is_empty(),
            Requirement::Target => !m.sets().is_empty() || !m.reference_points().is_empty(),
            Requirement::Material => !m.materials().is_empty(),
            Requirement::Section => !m.sections().is_empty(),
            Requirement::ReferencePoint => !m.reference_points().is_empty(),
            Requirement::Coupling => !m.couplings().is_empty(),
            Requirement::Contact => !m.contacts().is_empty(),
            Requirement::Tie => !m.ties().is_empty(),
            Requirement::Bond => !m.bonds().is_empty(),
            Requirement::Mass => !m.masses().is_empty(),
            Requirement::Spring => !m.springs().is_empty(),
            Requirement::Connector => !m.connectors().is_empty(),
            Requirement::BoundaryCondition => !m.boundary_conditions().is_empty(),
            Requirement::Load => !m.loads().is_empty(),
            Requirement::Amplitude => !m.amplitudes().is_empty(),
            Requirement::FluidDomain => !m.fluid_domains().is_empty(),
            Requirement::FluidAnalysis => !m.fluid_domains().is_empty() || !m.fluid_regions().is_empty(),
            Requirement::FluidRegion => !m.fluid_regions().is_empty(),
            Requirement::InitialField => !m.initial_fields().is_empty(),
            Requirement::Step => !m.steps().is_empty(),
            Requirement::LinearStaticStep => m.linear_static_steps().next().is_some(),
            Requirement::Combination => !m.combinations().is_empty(),
            Requirement::ActiveStep => m.idle_steps().next().is_none(),
            Requirement::Result => s.result_steps().next().is_some(),
            Requirement::FluidResult
            | Requirement::FluidFvResult
            | Requirement::FlowResult
            | Requirement::ModalResult
            | Requirement::DisplacementResult
            | Requirement::StressResult
            | Requirement::LinearStaticResult => solved_kinds(s, |k| self.fits(k) == Some(true)),
            Requirement::ExternalResults => s.external_results().is_some(),
            Requirement::AnimationSource => {
                if crate::external_view::visible(s).is_some() {
                    s.external_results().is_some_and(|data| data.frames.len() > 1)
                } else {
                    s.result_steps().next().is_some()
                }
            }
            Requirement::ResultsShown => s.results_view.is_some() || crate::external_view::visible(s).is_some(),
            Requirement::SavedView => !s.view.views.is_empty(),
            Requirement::Render => !s.view.renders.is_empty(),
        }
    }

    /// What is missing, as a noun phrase ("a material").
    pub fn what(self) -> &'static str {
        match self {
            Requirement::Design => "an open design",
            Requirement::Geometry => "geometry (an open design or an imported surface)",
            Requirement::Datum => "a datum",
            Requirement::DatumPlane => "a datum plane",
            Requirement::DatumAxis => "a datum axis",
            Requirement::DatumPoint => "a datum point",
            Requirement::Partition => "a partition",
            Requirement::FaceMerge => "a face merge",
            Requirement::Stitch => "a stitch",
            Requirement::FaceSplit => "a face split",
            Requirement::Defeature => "a defeature",
            Requirement::Midsurface => "a midsurface",
            Requirement::Seed => "a seed",
            Requirement::SizeControl => "a local size",
            Requirement::GlobalSize => "a global size",
            Requirement::MeshPlan => "a mesh plan",
            Requirement::Relaxation => "a relaxation field",
            Requirement::Nodes => "mesh nodes",
            Requirement::Mesh | Requirement::Analysable => "a mesh",
            Requirement::ElementMaterial | Requirement::Material => "a material",
            Requirement::ElementSection | Requirement::Section => "a section",
            Requirement::Set => "a set",
            Requirement::Target => "a set or a reference point",
            Requirement::ReferencePoint => "a reference point",
            Requirement::Coupling => "a coupling",
            Requirement::Contact => "a contact",
            Requirement::Tie => "a tie",
            Requirement::Bond => "a bond",
            Requirement::Mass => "a point mass",
            Requirement::Spring => "a spring or dashpot",
            Requirement::Connector => "a connector",
            Requirement::BoundaryCondition => "a boundary condition",
            Requirement::Load => "a load",
            Requirement::Amplitude => "an amplitude",
            Requirement::FluidDomain => "a lattice Boltzmann fluid domain (a finite-volume fluid region is not one)",
            Requirement::FluidAnalysis => "a fluid domain or region",
            Requirement::FluidRegion => "a fluid region",
            Requirement::InitialField => "an initial field",
            Requirement::Step => "a step",
            Requirement::LinearStaticStep => "a linear static step",
            Requirement::Combination => "a load combination",
            Requirement::ActiveStep => "every static step with its boundary conditions and loads active",
            Requirement::Result => "a solved step",
            Requirement::ExternalResults => "imported VTU results",
            Requirement::AnimationSource => "a solved step or an imported time series",
            Requirement::ResultsShown => "results on the display",
            Requirement::FluidResult => "a solved fluid step",
            Requirement::FluidFvResult => "a solved finite-volume fluid step",
            Requirement::FlowResult => "a solved fluid step",
            Requirement::ModalResult => "a solved frequency, buckling or cavity step",
            Requirement::DisplacementResult => "a solved static, frequency, harmonic or explicit step",
            Requirement::StressResult => "a solved static or explicit step",
            Requirement::LinearStaticResult => "a solved linear static step",
            Requirement::SavedView => "a saved view",
            Requirement::Render => "a render",
        }
    }

    /// For a requirement on the kind of a solved step: what results of the other kinds lack ("displacements").
    pub fn lacked(self) -> Option<&'static str> {
        match self {
            Requirement::DisplacementResult => Some("displacements (flow and heat results have none)"),
            Requirement::ModalResult => Some("mode shapes (only frequency, buckling and cavity steps have them)"),
            Requirement::StressResult => Some("stresses (only static and explicit steps have them)"),
            Requirement::LinearStaticResult => Some("linear static stresses to linearise"),
            Requirement::FluidResult => Some("lattice Boltzmann flow fields (a finite-volume step's forces are under Forces)"),
            Requirement::FluidFvResult => Some("finite-volume flow fields"),
            Requirement::FlowResult => Some("flow fields"),
            _ => None,
        }
    }

    /// The command that provides it.
    pub fn provider(self) -> &'static str {
        match self {
            Requirement::Design | Requirement::Geometry => "geometry.open",
            Requirement::Datum | Requirement::DatumPlane => "geometry.datum",
            Requirement::DatumAxis => "geometry.datum.axis",
            Requirement::DatumPoint => "geometry.datum.point",
            Requirement::Partition => "geometry.partition",
            Requirement::FaceMerge => "geometry.faces.merge",
            Requirement::Stitch => "geometry.stitch",
            Requirement::FaceSplit => "geometry.face.split",
            Requirement::Defeature => "geometry.defeature",
            Requirement::Midsurface => "geometry.midsurface",
            Requirement::Seed => "mesh.seed.edge",
            Requirement::SizeControl => "mesh.size.set",
            Requirement::GlobalSize => "mesh.size.global",
            Requirement::MeshPlan => "mesh.plan",
            Requirement::Relaxation => "mesh.node.relax",
            Requirement::Nodes => "mesh.node.add",
            Requirement::Mesh | Requirement::Analysable => "mesh.tet.generate",
            Requirement::ElementMaterial | Requirement::Material => "model.material.create",
            Requirement::ElementSection | Requirement::Section => "model.section.create",
            Requirement::Set | Requirement::Target => "model.set.create",
            Requirement::ReferencePoint => "model.reference_point.create",
            Requirement::Coupling => "model.coupling.create",
            Requirement::Contact => "interaction.contact.pair",
            Requirement::Tie => "interaction.tie",
            Requirement::Bond => "interaction.bond",
            Requirement::Mass => "model.mass.create",
            Requirement::Spring => "model.spring.create",
            Requirement::Connector => "model.connector.create",
            Requirement::BoundaryCondition => "model.boundary_condition.create",
            Requirement::Load => "model.load.create",
            Requirement::Amplitude => "model.amplitude.create",
            Requirement::FluidDomain => "model.fluid_domain.create",
            Requirement::FluidAnalysis => "model.fluid_region.create",
            Requirement::FluidRegion => "model.fluid_region.create",
            Requirement::InitialField => "model.initial_field.map",
            Requirement::Step | Requirement::LinearStaticStep => "model.step.create",
            Requirement::Combination => "model.combination.create",
            Requirement::ActiveStep => "model.step.activate",
            Requirement::Result => "solve.run",
            Requirement::ExternalResults => "results.import.vtu",
            Requirement::AnimationSource => "results.import.vtu",
            Requirement::ResultsShown => "results.contour",
            Requirement::FluidResult
            | Requirement::ModalResult
            | Requirement::DisplacementResult
            | Requirement::StressResult
            | Requirement::LinearStaticResult => "solve.run",
            Requirement::FluidFvResult | Requirement::FlowResult => "solve.fluid",
            Requirement::SavedView => "view.save",
            Requirement::Render => "results.render.save",
        }
    }

    /// Where the provider is on the toolbar: "Materials › Material".
    pub fn place(self) -> String {
        let id = self.provider();
        match catalogue::entry_of(id) {
            Some(c) => format!("{} › {}", c.tab.label(), c.label),
            None => id.to_string(),
        }
    }
}

impl crate::schema::Collection {
    /// What an item of the collection is as a requirement: its [`Requirement::provider`] is the
    /// command that makes one, which a form offers when a reference field has nothing to pick.
    pub fn requirement(self) -> Requirement {
        use crate::schema::Collection as C;
        match self {
            C::Set => Requirement::Set,
            C::Material => Requirement::Material,
            C::Section => Requirement::Section,
            C::ReferencePoint => Requirement::ReferencePoint,
            C::Coupling => Requirement::Coupling,
            C::Contact => Requirement::Contact,
            C::Tie => Requirement::Tie,
            C::Bond => Requirement::Bond,
            C::Mass => Requirement::Mass,
            C::Spring => Requirement::Spring,
            C::Connector => Requirement::Connector,
            C::BoundaryCondition => Requirement::BoundaryCondition,
            C::Load => Requirement::Load,
            C::Amplitude => Requirement::Amplitude,
            C::FluidDomain => Requirement::FluidDomain,
            C::FluidRegion => Requirement::FluidRegion,
            C::Step => Requirement::Step,
            C::LinearStaticStep => Requirement::LinearStaticStep,
            C::Combination => Requirement::Combination,
            C::SolvedStep => Requirement::Result,
            C::Body | C::Instance | C::Sketch => Requirement::Design,
            C::Datum => Requirement::Datum,
            C::DatumPlane => Requirement::DatumPlane,
            C::DatumAxis => Requirement::DatumAxis,
            C::DatumPoint => Requirement::DatumPoint,
            C::Partition => Requirement::Partition,
            C::FaceMerge => Requirement::FaceMerge,
            C::Stitch => Requirement::Stitch,
            C::FaceSplit => Requirement::FaceSplit,
            C::SizeControl => Requirement::SizeControl,
            C::Defeature => Requirement::Defeature,
            C::Midsurface => Requirement::Midsurface,
            C::InitialField => Requirement::InitialField,
            C::MeshPlan => Requirement::MeshPlan,
            C::Relaxation => Requirement::Relaxation,
            C::SavedView => Requirement::SavedView,
            C::Render => Requirement::Render,
        }
    }
}

/// A requirement the session does not meet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Missing(pub Requirement);

impl std::fmt::Display for Missing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Needs {} — {}", self.0.what(), self.0.place())
    }
}

/// Why a command cannot run now: every requirement it misses, in its spec's order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unavailable {
    pub command: &'static str,
    pub missing: Vec<Missing>,
    /// In place of [`Requirement::Design`]'s line, when the session has imported surfaces and no
    /// design: why they do not stand in for one (triangles without a B-rep, #1049), naming the
    /// first surface's file and the way out.
    pub no_brep: Option<String>,
    /// The session has solved steps, none of the kind a missing result requirement asks for: its line says what those
    /// results lack instead of asking for a solve.
    pub solved: bool,
}

impl std::fmt::Display for Unavailable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let head = if self.solved && self.missing.iter().all(|Missing(r)| r.lacked().is_some()) {
            "does not apply to these results"
        } else {
            "cannot run yet"
        };
        write!(f, "{} {head}. {}", self.command, self.joined("; "))
    }
}

impl Unavailable {
    fn joined(&self, separator: &str) -> String {
        self.missing
            .iter()
            .map(|m| match (&self.no_brep, m, self.solved.then(|| m.0.lacked()).flatten()) {
                (Some(why), Missing(Requirement::Design), _) => why.clone(),
                (_, _, Some(lacked)) => format!("The solved steps have no {lacked}"),
                _ => m.to_string(),
            })
            .collect::<Vec<_>>()
            .join(separator)
    }

    /// The missing pieces, one per line.
    pub fn lines(&self) -> String {
        self.joined("\n")
    }

    /// A hover text: `head`, then the missing pieces when there are any.
    pub fn tip(head: &str, missing: Option<&Unavailable>) -> String {
        match missing {
            Some(u) => format!("{head}\n\n{}", u.lines()),
            None => head.to_string(),
        }
    }

    /// As JSON for the control channel and listings: `{"reason", "missing": [{"requirement",
    /// "what", "provider", "place"}]}`.
    pub fn to_json(&self) -> serde_json::Value {
        let missing: Vec<serde_json::Value> = self
            .missing
            .iter()
            .map(|Missing(r)| serde_json::json!({"requirement": r, "what": r.what(), "provider": r.provider(), "place": r.place()}))
            .collect();
        serde_json::json!({"reason": self.lines(), "missing": missing})
    }
}

impl Session {
    /// Whether `spec` belongs with the step the results view shows, or with the first solved step when none is shown (a
    /// file just opened): false when one of its result-kind requirements does not fit that step's kind. True when
    /// nothing is solved.
    pub fn applies_to_shown(&self, spec: &CommandSpec) -> bool {
        let step = self.results_view.as_ref().map(|v| v.step.clone()).or_else(|| self.result_steps().next().map(|(name, _)| name.to_string()));
        let Some((r, _)) = step.and_then(|step| self.latest_result(&step)) else { return true };
        let kind = r.kind();
        spec.requires.iter().all(|req| req.fits(&kind) != Some(false))
    }

    /// Whether `spec` can run now: `Err` names every requirement it misses.
    pub fn availability(&self, spec: &CommandSpec) -> std::result::Result<(), Unavailable> {
        let missing: Vec<Missing> = spec.requires.iter().filter(|r| !r.met(self)).map(|&r| Missing(r)).collect();
        if missing.is_empty() {
            return Ok(());
        }
        let no_brep = (self.design.is_none() && missing.contains(&Missing(Requirement::Design)))
            .then(|| self.surfaces.first())
            .flatten()
            .map(|t| fieldcraft_geometry::formats::no_brep(if t.file.is_empty() { &t.name } else { &t.file }));
        let solved = Requirement::Result.met(self);
        Err(Unavailable { command: spec.id, missing, no_brep, solved })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EngineError, commands};
    use serde_json::json;

    /// A command that needs a result of another kind says what the solved steps lack, not that a solve is missing.
    #[test]
    fn a_result_of_another_kind_is_named_not_a_missing_solve() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        for id in ["results.deformed", "results.modes", "results.reactions"] {
            let u = s.availability(crate::find_command(id).unwrap()).unwrap_err();
            let text = u.to_string();
            assert!(text.contains("does not apply to these results") && text.contains("The solved steps have no"), "{id}: {text}");
        }
        let u = Session::default().availability(crate::find_command("results.deformed").unwrap()).unwrap_err();
        assert!(u.to_string().contains("cannot run yet"), "{u}");
    }

    /// The shown step's kind decides which result commands apply: a flow step hides the solid ones, a static step the fluid ones, a modal step keeps modes.
    #[test]
    fn applies_to_shown_follows_the_shown_steps_kind() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        s.execute("results.contour", &json!({"step": "Flow", "field": "vorticity"})).unwrap();
        for id in ["results.deformed", "results.modes", "results.reactions", "results.linearize"] {
            assert!(!s.applies_to_shown(crate::find_command(id).unwrap()), "{id}");
        }
        assert!(!s.applies_to_shown(crate::find_command("results.openfoam").unwrap()), "results.openfoam");
        s.execute("results.clear", &json!({})).unwrap();
        assert!(!s.applies_to_shown(crate::find_command("results.deformed").unwrap()), "no step shown: the first solved step's kind");
        assert!(s.applies_to_shown(crate::find_command("results.animate").unwrap()), "the flow has frames to play");
        for id in ["results.contour", "results.streamlines", "results.fluid.forces"] {
            assert!(s.applies_to_shown(crate::find_command(id).unwrap()), "{id}");
        }
    }

    /// A steady heat result has nothing to animate: Animate does not apply to it, nor the solid displays.
    #[test]
    fn a_steady_heat_result_has_no_animation() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2}}},
            {"command": "model.boundary_condition.create", "params": {"name": "cold", "type": "temperature", "target": {"set": "root"}, "value": 0}},
            {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "tip"}, "value": 100}},
            {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["cold", "hot"]}},
        ]))
        .unwrap();
        s.execute("solve.heat", &json!({"step": "Heat"})).unwrap();
        for id in ["results.animate", "results.deformed"] {
            assert!(!s.applies_to_shown(crate::find_command(id).unwrap()), "{id}");
        }
        assert!(s.applies_to_shown(crate::find_command("results.contour").unwrap()));
    }

    fn missing(s: &Session, id: &str) -> Vec<Requirement> {
        let spec = crate::find_command(id).unwrap();
        s.availability(spec).err().map(|u| u.missing.into_iter().map(|Missing(r)| r).collect()).unwrap_or_default()
    }

    /// Every command in an empty session is either available or names what it misses, with the
    /// toolbar entry that provides it; and running one that misses something fails at once with
    /// that same message, leaving the session as it was.
    #[test]
    fn every_command_in_an_empty_session_runs_or_names_what_it_misses() {
        for spec in commands() {
            let mut s = Session::default();
            match s.availability(spec) {
                Ok(()) => {}
                Err(u) => {
                    assert!(!u.missing.is_empty(), "{}", spec.id);
                    for Missing(r) in &u.missing {
                        assert!(crate::find_command(r.provider()).is_some(), "{}: {r:?}", spec.id);
                        assert!(catalogue::entry_of(r.provider()).is_some(), "{}: {r:?} has no toolbar entry", spec.id);
                        assert!(!r.met(&s));
                    }
                    let journal = s.journal.len();
                    let e = s.execute(spec.id, &json!({})).unwrap_err();
                    assert_eq!(e, EngineError::Unavailable(u.clone()), "{}", spec.id);
                    assert!(e.to_string().contains("Needs "), "{e}");
                    assert_eq!(s.journal.len(), journal);
                }
            }
        }
    }

    /// Each provider meets what it provides on its own: a requirement is never one its provider
    /// itself cannot meet from an empty model (no circular greying).
    #[test]
    fn providers_are_not_greyed_by_what_they_provide() {
        for spec in commands() {
            for r in spec.requires {
                let provider = crate::find_command(r.provider()).unwrap();
                assert!(!provider.requires.contains(r), "{} provides {r:?} but requires it", provider.id);
            }
        }
    }

    /// A collection's requirement is met exactly when it has a name to pick, and its provider is
    /// a command on the toolbar.
    #[test]
    fn collections_require_what_they_list() {
        use crate::schema::Collection as C;
        let all = [
            C::Set,
            C::Material,
            C::Section,
            C::ReferencePoint,
            C::Coupling,
            C::Contact,
            C::Tie,
            C::Bond,
            C::Mass,
            C::Spring,
            C::Connector,
            C::BoundaryCondition,
            C::Load,
            C::Amplitude,
            C::FluidDomain,
            C::FluidRegion,
            C::Step,
            C::LinearStaticStep,
            C::Combination,
            C::SolvedStep,
            C::Body,
            C::Datum,
            C::DatumPlane,
            C::DatumAxis,
            C::DatumPoint,
            C::Partition,
            C::FaceMerge,
            C::Stitch,
            C::FaceSplit,
            C::Defeature,
            C::Midsurface,
        ];
        let empty = Session::default();
        for c in all {
            let r = c.requirement();
            assert!(empty.names(c).is_empty() && !r.met(&empty), "{c:?}");
            assert!(catalogue::entry_of(r.provider()).is_some(), "{c:?}");
        }
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        assert!(C::Material.requirement().met(&s) && s.names(C::Material) == ["Steel"]);
    }

    #[test]
    fn targeted_requirements() {
        let empty = Session::default();
        assert_eq!(missing(&empty, "model.material.plasticity"), [Requirement::Material]);
        assert_eq!(missing(&empty, "results.contour"), [Requirement::Result]);
        assert_eq!(missing(&empty, "solve.static"), [Requirement::Analysable, Requirement::Step]);
        assert_eq!(missing(&empty, "mesh.tet.generate"), [Requirement::Design]);
        assert!(missing(&empty, "model.material.create").is_empty());
        assert!(missing(&empty, "model.step.create").is_empty());

        // Meshed, nothing defined: solving needs a material, a section and a step.
        let mut meshed = Session::default();
        let cube = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        meshed.execute("mesh.block", &json!({"body": "B", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1]})).unwrap();
        assert_eq!(missing(&meshed, "solve.static"), [Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step]);
        let e = meshed.execute("solve.run", &json!({})).unwrap_err().to_string();
        assert_eq!(
            e,
            "solve.run cannot run yet. Needs a material — Materials › Material; Needs a section — Materials › Section; Needs a step — Steps › Step"
        );

        // A static step that activates none of the model's boundary conditions and loads is not
        // ready to solve: the button says so, the check names the step and what it leaves out,
        // and so does the solve (A4-3).
        let mut idle = Session::default();
        crate::cmd::solve::tests::cantilever(&mut idle);
        idle.execute("model.step.create", &json!({"name": "Idle", "procedure": {"type": "static"}})).unwrap();
        assert_eq!(missing(&idle, "solve.run"), [Requirement::ActiveStep]);
        let check = idle.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("step `Idle`") && check.contains("clamp") && check.contains("push"), "{check}");
        let e = idle.execute("solve.static", &json!({"step": "Idle"})).unwrap_err().to_string();
        assert!(e.contains("step `Idle`") && e.contains("clamp") && e.contains("push"), "{e}");
        // A frequency step may be free-free.
        idle.execute("model.step.delete", &json!({"name": "Idle"})).unwrap();
        idle.execute("model.step.create", &json!({"name": "Free", "procedure": {"type": "frequency", "modes": 4}})).unwrap();
        assert!(missing(&idle, "solve.run").is_empty());

        // A defined, solved cantilever: everything a result needs is there.
        let mut solved = Session::default();
        crate::cmd::solve::tests::cantilever(&mut solved);
        assert!(missing(&solved, "solve.run").is_empty());
        solved.execute("solve.run", &json!({})).unwrap();
        for id in ["results.contour", "results.deformed", "solve.probe", "results.clear", "model.material.plasticity"] {
            assert!(missing(&solved, id).is_empty(), "{id}");
        }
    }
}
