//! The browser (left): the model as a tree, with no row of its own (the document tab names it).
//! Geometry (the parts and assemblies of [`crate::parts`], their bodies, datums and partitions)
//! and Mesh (one row per part when there are several) with eye toggles, then the model's
//! definitions in setup order (materials, sets, sections, fluid domains, interactions, loads,
//! boundary conditions and amplitudes, steps)
//! with counts (Loads & BCs and Interactions with eye toggles for their viewport symbols), and
//! the solved steps' results. Clicking a definition, datum or partition selects it (its
//! properties show on the right), a double click opens its edit form, and clicking a result step
//! shows it. Each item the viewport draws on its own (bodies, surfaces, datums, boundary
//! conditions, loads, reference points, couplings) has its own eye, and a right click on an item
//! opens its menu ([`crate::menu`]: edit, hide, isolate, active in step, delete).
//! Ctrl+click (Cmd on macOS) adds a definition to the selection or takes it out, and Shift+click
//! selects every definition from the selected one to it ([`AlsoSelected`]), to delete them at once.
//! Up and Down move keyboard focus through the expanded tree and scroll the focused row into view.
//!
//! The tree lists only what the model has: a node shows once it holds an item ([`holds`]), so an
//! empty model shows none; the setup's progress and the next step to take are the Stages dock's
//! and the Study card's, so the rows carry no status marks. The card is as tall as its rows.
//!
//! Rows are the kit's tree rows (`solidcraft_ui_kit::tree_row`), as SolidCraft's browser draws
//! them; the motion arrow on a moving boundary condition's icon is FieldCraft's own.

use egui::{Color32, FontId, Rect, Sense, Stroke, Vec2, pos2, vec2};
use fieldcraft_engine::schema::Collection;
use fieldcraft_model::{ElementKind, Model};
use serde::Serialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::ModelApp;
use crate::menu::{self, Action, Target};
use crate::parts::{self, Kind, PartMesh, Parts};
use crate::theme::Tokens;
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};

/// The browser's top-level nodes below the model, in order (`ui.inspect`'s `browser`): the order a
/// model is set up in, top to bottom, as the Stages dock and the ribbon read left to right
/// (#1589): a step comes after the loads it activates, and the interactions before them.
pub const NODES: [&str; 10] = ["geometry", "mesh", "materials", "sets", "sections", "fluids", "interactions", "loads", "steps", "results"];

/// Whether `node` holds anything the tree lists under it: the tree draws only such nodes.
fn holds(app: &ModelApp, node: &str) -> bool {
    let m = &app.session.model;
    match node {
        "geometry" => {
            app.session.design.is_some() || !app.session.surfaces.is_empty() || !geometry_items(m).is_empty() || !parts_of(app).nodes.is_empty()
        }
        "mesh" => !m.nodes().is_empty() || !m.seeds().is_empty() || m.global_size().is_some() || !mesh_items(m).is_empty(),
        "results" => app.session.external_results().is_some() || has_native_results(app),
        key => GROUPS.iter().find(|(k, ..)| *k == key).is_some_and(|(_, _, kinds)| !group_items(m, key, kinds).is_empty()),
    }
}

fn has_native_results(app: &ModelApp) -> bool {
    app.session.result_steps().next().is_some() || !app.session.view.views.is_empty() || !app.session.view.renders.is_empty()
}

/// Each top-level node as the tree draws it, for `ui.inspect`: `[{node, shown}]`, `shown` whether
/// the tree draws the node ([`holds`]).
pub fn describe(app: &mut ModelApp) -> Value {
    Value::Array(NODES.iter().map(|node| json!({"node": node, "shown": holds(app, node)})).collect())
}

/// A kind of model definition.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Def {
    Set,
    Material,
    Section,
    Step,
    BoundaryCondition,
    Load,
    ReferencePoint,
    Coupling,
    Contact,
    /// A tie between two surfaces (`interaction.tie`).
    Tie,
    /// Two bodies held to each other where faces touch (`interaction.bond`).
    Bond,
    FluidDomain,
    /// A finite-volume fluid region (`model.fluid_region.*`).
    FluidRegion,
    /// A datum plane, axis or point.
    Datum,
    Partition,
    /// A point mass (`model.mass.create`).
    Mass,
    /// A spring or dashpot (`model.spring.create`).
    Spring,
    /// A mechanical connector (`model.connector.create`).
    Connector,
    /// A local element size (`mesh.size.set`).
    SizeControl,
    /// Faces meshed as one (`geometry.faces.merge`), or a face absorbed into a neighbour
    /// (`geometry.face.absorb`, a merge that keeps its neighbour's name).
    FaceMerge,
    /// A face split along a datum plane (`geometry.face.split`).
    FaceSplit,
    /// An imported surface's gaps closed (`geometry.stitch`).
    Stitch,
    /// Features of the design taken out for meshing (`geometry.defeature`).
    Defeature,
    /// A thin solid's walls as surfaces, in its place (`geometry.midsurface`).
    Midsurface,
    /// The temperature or stress the nodes start from (`model.initial_field.map`).
    InitialField,
    /// A body's saved hex-meshing plan (`mesh.plan`), applied by `mesh.plan.apply`.
    MeshPlan,
    /// A relaxation field kept by `mesh.node.relax`, applied by `mesh.node.relax.apply`.
    Relaxation,
    /// A named time history that scales loads and boundary conditions (`model.amplitude.create`).
    Amplitude,
}

impl Def {
    pub const ALL: [Def; 28] = [
        Def::Set,
        Def::Material,
        Def::Section,
        Def::Step,
        Def::BoundaryCondition,
        Def::Load,
        Def::ReferencePoint,
        Def::Coupling,
        Def::Contact,
        Def::Tie,
        Def::Bond,
        Def::FluidDomain,
        Def::FluidRegion,
        Def::Datum,
        Def::Partition,
        Def::Mass,
        Def::Spring,
        Def::Connector,
        Def::SizeControl,
        Def::FaceMerge,
        Def::FaceSplit,
        Def::Stitch,
        Def::Defeature,
        Def::Midsurface,
        Def::InitialField,
        Def::MeshPlan,
        Def::Relaxation,
        Def::Amplitude,
    ];

    /// The kind `model.rename` takes for it; `None` for a partition (its cut faces are named
    /// after it) and the meshing helpers `model.rename` does not take.
    pub fn rename_kind(self) -> Option<&'static str> {
        Some(match self {
            Def::Set => "set",
            Def::Material => "material",
            Def::Section => "section",
            Def::Step => "step",
            Def::BoundaryCondition => "boundary_condition",
            Def::Load => "load",
            Def::ReferencePoint => "reference_point",
            Def::Coupling => "coupling",
            Def::Contact => "contact",
            Def::Tie => "tie",
            Def::Bond => "bond",
            Def::FluidDomain => "fluid_domain",
            Def::FluidRegion => return None,
            Def::Datum => "datum",
            Def::Mass => "point_mass",
            Def::Spring => "spring",
            Def::Connector => "connector",
            Def::Amplitude => "amplitude",
            Def::Partition
            | Def::SizeControl
            | Def::FaceMerge
            | Def::FaceSplit
            | Def::Stitch
            | Def::Defeature
            | Def::Midsurface
            | Def::InitialField
            | Def::MeshPlan
            | Def::Relaxation => return None,
        })
    }

    /// The kind of setup symbols a definition of this kind draws, if any.
    pub fn symbols(self) -> Option<fieldcraft_render::glyphs::Definition> {
        use fieldcraft_render::glyphs::Definition;
        Some(match self {
            Def::BoundaryCondition => Definition::BoundaryCondition,
            Def::Load => Definition::Load,
            Def::ReferencePoint => Definition::ReferencePoint,
            Def::Coupling => Definition::Coupling,
            Def::Contact => Definition::Contact,
            Def::Tie => Definition::Tie,
            Def::Step => Definition::Step,
            Def::Bond
            | Def::Set
            | Def::Material
            | Def::Section
            | Def::FluidDomain
            | Def::FluidRegion
            | Def::Datum
            | Def::Partition
            | Def::Mass
            | Def::Spring
            | Def::Connector
            | Def::SizeControl
            | Def::FaceMerge
            | Def::FaceSplit
            | Def::Stitch
            | Def::Defeature
            | Def::Midsurface
            | Def::InitialField
            | Def::MeshPlan
            | Def::Relaxation
            | Def::Amplitude => return None,
        })
    }

    /// The reference fields that name one of these.
    pub fn collection(self) -> Collection {
        match self {
            Def::Set => Collection::Set,
            Def::Material => Collection::Material,
            Def::Section => Collection::Section,
            Def::Step => Collection::Step,
            Def::BoundaryCondition => Collection::BoundaryCondition,
            Def::Load => Collection::Load,
            Def::ReferencePoint => Collection::ReferencePoint,
            Def::Coupling => Collection::Coupling,
            Def::Contact => Collection::Contact,
            Def::Tie => Collection::Tie,
            Def::Bond => Collection::Bond,
            Def::FluidDomain => Collection::FluidDomain,
            Def::FluidRegion => Collection::FluidRegion,
            Def::Datum => Collection::Datum,
            Def::Partition => Collection::Partition,
            Def::Mass => Collection::Mass,
            Def::Spring => Collection::Spring,
            Def::Connector => Collection::Connector,
            Def::SizeControl => Collection::SizeControl,
            Def::FaceMerge => Collection::FaceMerge,
            Def::FaceSplit => Collection::FaceSplit,
            Def::Stitch => Collection::Stitch,
            Def::Defeature => Collection::Defeature,
            Def::Midsurface => Collection::Midsurface,
            Def::InitialField => Collection::InitialField,
            Def::MeshPlan => Collection::MeshPlan,
            Def::Relaxation => Collection::Relaxation,
            Def::Amplitude => Collection::Amplitude,
        }
    }

    /// Its short name: `model.<stem>.create|edit|delete` for the model's definitions, and the
    /// row ids' kind.
    pub fn stem(self) -> &'static str {
        match self {
            Def::Set => "set",
            Def::Material => "material",
            Def::Section => "section",
            Def::Step => "step",
            Def::BoundaryCondition => "boundary_condition",
            Def::Load => "load",
            Def::ReferencePoint => "reference_point",
            Def::Coupling => "coupling",
            Def::Contact => "contact",
            Def::Tie => "tie",
            Def::Bond => "bond",
            Def::FluidDomain => "fluid_domain",
            Def::FluidRegion => "fluid_region",
            Def::Datum => "datum",
            Def::Partition => "partition",
            Def::Mass => "mass",
            Def::Spring => "spring",
            Def::Connector => "connector",
            Def::SizeControl => "size_control",
            Def::FaceMerge => "face_merge",
            Def::FaceSplit => "face_split",
            Def::Stitch => "stitch",
            Def::Defeature => "defeature",
            Def::Midsurface => "midsurface",
            Def::InitialField => "initial_field",
            Def::MeshPlan => "mesh_plan",
            Def::Relaxation => "relaxation",
            Def::Amplitude => "amplitude",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Def::Set => "Set",
            Def::Material => "Material",
            Def::Section => "Section",
            Def::Step => "Step",
            Def::BoundaryCondition => "Boundary Condition",
            Def::Load => "Load",
            Def::ReferencePoint => "Reference Point",
            Def::Coupling => "Coupling",
            Def::Contact => "Contact",
            Def::Tie => "Tie",
            Def::Bond => "Bond",
            Def::FluidDomain => "Fluid Domain",
            Def::FluidRegion => "Fluid Region",
            Def::Datum => "Datum",
            Def::Partition => "Partition",
            Def::Mass => "Point Mass",
            Def::Spring => "Spring or Dashpot",
            Def::Connector => "Connector",
            Def::SizeControl => "Size Control",
            Def::FaceMerge => "Face Merge",
            Def::FaceSplit => "Face Split",
            Def::Stitch => "Stitch",
            Def::Defeature => "Defeature",
            Def::Midsurface => "Midsurface",
            Def::InitialField => "Initial Field",
            Def::MeshPlan => "Mesh Plan",
            Def::Relaxation => "Relaxation Field",
            Def::Amplitude => "Amplitude",
        }
    }

    /// Its icon: the catalogue entry that creates it.
    pub fn icon(self) -> &'static str {
        match self {
            Def::Set => "model.set.create",
            Def::Material => "model.material.create",
            Def::Section => "model.section.create",
            Def::Step => "model.step.create",
            Def::BoundaryCondition => "model.boundary_condition.create",
            Def::Load => "model.load.create",
            Def::ReferencePoint => "model.reference_point.create",
            Def::Coupling => "model.coupling.create",
            Def::Contact => "interaction.contact.pair",
            Def::Tie => "interaction.tie",
            Def::Bond => "interaction.bond",
            Def::FluidDomain => "model.fluid_domain.create",
            // The region commands are listed under the fluid domain entry (no icon of their own).
            Def::FluidRegion => "model.fluid_domain.create",
            Def::Datum => "geometry.datum",
            Def::Partition => "geometry.partition",
            Def::Mass => "model.mass.create",
            Def::Spring => "model.spring.create",
            Def::Connector => "model.connector.create",
            Def::SizeControl => "mesh.size.set",
            Def::FaceMerge => "geometry.faces.merge",
            Def::FaceSplit => "geometry.face.split",
            Def::Stitch => "geometry.stitch",
            Def::Defeature => "geometry.defeature",
            Def::Midsurface => "geometry.midsurface",
            // Mapped from the Loads entry (the catalogue has no entry of its own for it).
            Def::InitialField => "model.load.create",
            Def::MeshPlan => "mesh.plan",
            Def::Relaxation => "mesh.node.relax",
            // Its own entry, the create command's icon (Loads & BCs › Amplitude).
            Def::Amplitude => "model.amplitude",
        }
    }

    /// The command of this kind with `verb` (`create`, `edit`, `delete`); contacts are
    /// interactions, created as pairs or general contact; datums and partitions are geometry
    /// (a datum's edit command depends on its kind: [`Def::edit`]). A size control, a
    /// defeature and a midsurface are edited by making them again under their name, and size controls are
    /// deleted by `mesh.size.clear` ([`Def::delete_params`]). Face merges, splits, stitches,
    /// initial fields, mesh plans and relaxation fields cannot be edited ([`Def::edit_command`]);
    /// plans and fields are applied instead ([`Def::apply`]).
    pub fn command(self, verb: &str) -> String {
        match (self, verb) {
            (Def::SizeControl, "create" | "edit") => "mesh.size.set".into(),
            (Def::SizeControl, "delete") => "mesh.size.clear".into(),
            (Def::Defeature, "create" | "edit") => "geometry.defeature".into(),
            (Def::Midsurface, "create" | "edit") => "geometry.midsurface".into(),
            (Def::FaceMerge | Def::FaceSplit | Def::Stitch | Def::MeshPlan | Def::Relaxation, "create") => self.icon().into(),
            (
                Def::FaceMerge | Def::FaceSplit | Def::Stitch | Def::Defeature | Def::Midsurface | Def::SizeControl | Def::MeshPlan | Def::Relaxation,
                _,
            ) => {
                format!("{}.{verb}", self.icon())
            }
            (Def::InitialField, "create") => "model.initial_field.map".into(),
            (Def::Contact, "create") => "interaction.contact.pair".into(),
            (Def::Contact, _) => format!("interaction.contact.{verb}"),
            (Def::Tie, "create") => "interaction.tie".into(),
            (Def::Bond, "create") => "interaction.bond".into(),
            (Def::Tie, _) => format!("interaction.tie.{verb}"),
            (Def::Bond, _) => format!("interaction.bond.{verb}"),
            (Def::Datum | Def::Partition, "create") => self.icon().into(),
            (Def::Datum | Def::Partition, _) => format!("geometry.{}.{verb}", self.stem()),
            _ => format!("model.{}.{verb}", self.stem()),
        }
    }

    /// The delete command's parameters for definition `name`: `{"name": name}`, or
    /// `{"names": [name]}` for a size control's `mesh.size.clear`.
    pub fn delete_params(self, name: &str) -> Value {
        match self {
            Def::SizeControl => json!({"names": [name]}),
            _ => json!({"name": name}),
        }
    }

    /// The command that applies definition `name` to the mesh, filled in (`mesh.plan.apply`,
    /// `mesh.node.relax.apply`); `None` for kinds that are not applied, or when it is gone.
    pub fn apply(self, m: &Model, name: &str) -> Option<(&'static str, Value)> {
        match self {
            Def::MeshPlan => m.mesh_plan(name).map(|_| ("mesh.plan.apply", json!({"plan": name}))),
            Def::Relaxation => m.relaxation(name).map(|_| ("mesh.node.relax.apply", json!({"field": name}))),
            _ => None,
        }
    }

    /// Whether definitions of this kind can be edited at all (by an edit command, or by making
    /// them again under their name).
    fn editable(self) -> bool {
        !matches!(self, Def::Partition | Def::FaceMerge | Def::FaceSplit | Def::Stitch | Def::InitialField | Def::MeshPlan | Def::Relaxation)
    }

    /// The command that edits definition `name` (without building its parameters); `None` when
    /// it is gone or cannot be edited.
    pub fn edit_command(self, m: &Model, name: &str) -> Option<String> {
        match self {
            _ if !self.editable() => None,
            Def::Datum => m.datum(name).map(|d| fieldcraft_engine::cmd::datum_edit_params(name, d).0.to_string()),
            _ => self.exists(m, name).then(|| self.command("edit")),
        }
    }

    /// The command that edits definition `name` and its parameters as it is, in `units` (its
    /// edit form, filled in); `None` when it is gone or cannot be edited (a partition).
    pub fn edit(self, m: &Model, name: &str, units: &fieldcraft_model::DisplaySystem) -> Option<(String, Value)> {
        let (command, params) = match self {
            _ if !self.editable() => return None,
            Def::Datum => m.datum(name).map(|d| {
                let (command, params) = fieldcraft_engine::cmd::datum_edit_params(name, d);
                (command.to_string(), params)
            })?,
            _ => (self.command("edit"), definition(m, self, name)?),
        };
        let mut params = params;
        if self == Def::Set
            && let Some(o) = params.as_object_mut()
        {
            // The mark a remesh leaves, not a parameter: defining the set again clears it.
            o.remove("stale");
        }
        // The model is in SI, the form in the display units: an edit that changes nothing must
        // give back the same values.
        let shown = fieldcraft_engine::units::shown_params(&command, &params, units).ok()?;
        Some((command, shown))
    }

    /// The viewport item it is, for the kinds the viewport draws one by one (and can hide).
    pub fn item_kind(self) -> Option<fieldcraft_engine::ItemKind> {
        use fieldcraft_engine::ItemKind as K;
        match self {
            Def::BoundaryCondition => Some(K::BoundaryCondition),
            Def::Load => Some(K::Load),
            Def::ReferencePoint => Some(K::ReferencePoint),
            Def::Coupling => Some(K::Coupling),
            Def::Datum => Some(K::Datum),
            _ => None,
        }
    }

    /// Definition `name` as [`Def::users`] lists it: `kind \`name\``.
    pub fn as_user(self, m: &Model, name: &str) -> String {
        let kind = match self {
            Def::Mass => Some("point mass".to_string()),
            Def::Spring => m.springs().get(name).map(|s| s.kind().to_string()),
            Def::Connector => m.connectors().get(name).map(|c| format!("{} connector", c.kind.label())),
            _ => None,
        };
        let kind = kind.unwrap_or_else(|| self.stem().replace('_', " "));
        format!("{kind} `{name}`")
    }

    /// The definitions that refer to `name`, as `kind \`name\`` strings: what refuses its
    /// deletion (a datum's partitions are deleted with it instead, when confirmed).
    ///
    /// [`Def::as_user`] gives the string for one definition.
    pub fn users(self, m: &Model, name: &str) -> Vec<String> {
        match self {
            Def::Set => m.set_users(name),
            Def::Material => m.material_users(name),
            Def::BoundaryCondition => m.boundary_condition_users(name),
            Def::Load => m.load_users(name),
            Def::ReferencePoint => m.reference_point_users(name),
            Def::FluidDomain => m.fluid_domain_users(name),
            Def::FluidRegion => m.fluid_region_users(name),
            Def::Step => m.step_users(name),
            Def::Datum => m.datum_users(name),
            Def::Amplitude => m.amplitude_users(name),
            Def::Section
            | Def::Coupling
            | Def::Contact
            | Def::Tie
            | Def::Bond
            | Def::Partition
            | Def::Mass
            | Def::Spring
            | Def::Connector
            | Def::SizeControl
            | Def::FaceMerge
            | Def::FaceSplit
            | Def::Stitch
            | Def::Defeature
            | Def::Midsurface
            | Def::InitialField
            | Def::MeshPlan
            | Def::Relaxation => Vec::new(),
        }
    }

    /// How many definitions of this kind the model has.
    pub fn count(self, m: &Model) -> usize {
        match self {
            Def::Set => m.sets().len(),
            Def::Material => m.materials().len(),
            Def::Section => m.sections().len(),
            Def::Step => m.steps().len(),
            Def::BoundaryCondition => m.boundary_conditions().len(),
            Def::Load => m.loads().len(),
            Def::ReferencePoint => m.reference_points().len(),
            Def::Coupling => m.couplings().len(),
            Def::Contact => m.contacts().len(),
            Def::Tie => m.ties().len(),
            Def::Bond => m.bonds().len(),
            Def::FluidDomain => m.fluid_domains().len(),
            Def::FluidRegion => m.fluid_regions().len(),
            Def::Datum => m.datums().len(),
            Def::Partition => m.partitions().len(),
            Def::Mass => m.masses().len(),
            Def::Spring => m.springs().len(),
            Def::Connector => m.connectors().len(),
            Def::SizeControl => m.size_controls().len(),
            Def::FaceMerge => m.face_merges().len(),
            Def::FaceSplit => m.face_splits().len(),
            Def::Stitch => m.stitches().len(),
            Def::Defeature => m.defeatures().len(),
            Def::Midsurface => m.midsurfaces().len(),
            Def::InitialField => m.initial_fields().len(),
            Def::MeshPlan => m.mesh_plans().len(),
            Def::Relaxation => m.relaxations().len(),
            Def::Amplitude => m.amplitudes().len(),
        }
    }

    /// Whether the model has a definition of this kind called `name`.
    pub fn exists(self, m: &Model, name: &str) -> bool {
        match self {
            Def::Set => m.sets().contains_key(name),
            Def::Material => m.materials().contains_key(name),
            Def::Section => m.sections().contains_key(name),
            Def::Step => m.step(name).is_some(),
            Def::BoundaryCondition => m.boundary_conditions().contains_key(name),
            Def::Load => m.loads().contains_key(name),
            Def::ReferencePoint => m.reference_points().contains_key(name),
            Def::Coupling => m.couplings().contains_key(name),
            Def::Contact => m.contacts().contains_key(name),
            Def::Tie => m.tie(name).is_some(),
            Def::Bond => m.bond(name).is_some(),
            Def::FluidDomain => m.fluid_domain(name).is_some(),
            Def::FluidRegion => m.fluid_region(name).is_some(),
            Def::Datum => m.datum(name).is_some(),
            Def::Partition => m.partitions().iter().any(|p| p.name == name),
            Def::Mass => m.mass(name).is_some(),
            Def::Spring => m.spring(name).is_some(),
            Def::Connector => m.connector(name).is_some(),
            Def::SizeControl => m.size_controls().contains_key(name),
            Def::FaceMerge => m.face_merges().iter().any(|f| f.name == name),
            Def::FaceSplit => m.face_splits().iter().any(|f| f.name == name),
            Def::Stitch => m.stitches().iter().any(|f| f.name == name),
            Def::Defeature => m.defeatures().iter().any(|f| f.name == name),
            Def::Midsurface => m.midsurfaces().iter().any(|f| f.name == name),
            Def::InitialField => m.initial_field(name).is_some(),
            Def::MeshPlan => m.mesh_plan(name).is_some(),
            Def::Relaxation => m.relaxation(name).is_some(),
            Def::Amplitude => m.amplitude(name).is_some(),
        }
    }

    /// The names of this kind's definitions, in the model's order.
    pub fn names(self, m: &Model) -> Vec<String> {
        match self {
            Def::Set => m.sets().keys().cloned().collect(),
            Def::Material => m.materials().keys().cloned().collect(),
            Def::Section => m.sections().keys().cloned().collect(),
            Def::Step => m.steps().iter().map(|s| s.name.clone()).collect(),
            Def::BoundaryCondition => m.boundary_conditions().keys().cloned().collect(),
            Def::Load => m.loads().keys().cloned().collect(),
            Def::ReferencePoint => m.reference_points().keys().cloned().collect(),
            Def::Coupling => m.couplings().keys().cloned().collect(),
            Def::Contact => m.contacts().keys().cloned().collect(),
            Def::Tie => m.ties().keys().cloned().collect(),
            Def::Bond => m.bonds().keys().cloned().collect(),
            Def::FluidDomain => m.fluid_domains().keys().cloned().collect(),
            Def::FluidRegion => m.fluid_regions().keys().cloned().collect(),
            Def::Datum => m.datums().keys().cloned().collect(),
            Def::Partition => m.partitions().iter().map(|p| p.name.clone()).collect(),
            Def::Mass => m.masses().keys().cloned().collect(),
            Def::Spring => m.springs().keys().cloned().collect(),
            Def::Connector => m.connectors().keys().cloned().collect(),
            Def::SizeControl => m.size_controls().keys().cloned().collect(),
            Def::FaceMerge => m.face_merges().iter().map(|f| f.name.clone()).collect(),
            Def::FaceSplit => m.face_splits().iter().map(|f| f.name.clone()).collect(),
            Def::Stitch => m.stitches().iter().map(|f| f.name.clone()).collect(),
            Def::Defeature => m.defeatures().iter().map(|f| f.name.clone()).collect(),
            Def::Midsurface => m.midsurfaces().iter().map(|f| f.name.clone()).collect(),
            Def::InitialField => m.initial_fields().keys().cloned().collect(),
            Def::MeshPlan => m.mesh_plans().keys().cloned().collect(),
            Def::Relaxation => m.relaxations().keys().cloned().collect(),
            Def::Amplitude => m.amplitudes().keys().cloned().collect(),
        }
    }
}

/// Whether a definition of `kind` named `name` still exists in `m`, without serializing it.
pub fn definition_exists(m: &Model, kind: Def, name: &str) -> bool {
    match kind {
        Def::SizeControl => m.size_controls().contains_key(name),
        Def::FaceMerge => m.face_merges().iter().any(|f| f.name == name),
        Def::FaceSplit => m.face_splits().iter().any(|f| f.name == name),
        Def::Stitch => m.stitches().iter().any(|f| f.name == name),
        Def::Defeature => m.defeatures().iter().any(|f| f.name == name),
        Def::Midsurface => m.midsurfaces().iter().any(|f| f.name == name),
        Def::InitialField => m.initial_field(name).is_some(),
        Def::MeshPlan => m.mesh_plan(name).is_some(),
        Def::Relaxation => m.relaxation(name).is_some(),
        Def::Amplitude => m.amplitude(name).is_some(),
        Def::Mass => m.mass(name).is_some(),
        Def::Spring => m.spring(name).is_some(),
        Def::Connector => m.connector(name).is_some(),
        Def::Set => m.sets().contains_key(name),
        Def::Material => m.materials().contains_key(name),
        Def::Section => m.sections().contains_key(name),
        Def::Step => m.step(name).is_some(),
        Def::BoundaryCondition => m.boundary_conditions().contains_key(name),
        Def::Load => m.loads().contains_key(name),
        Def::ReferencePoint => m.reference_points().contains_key(name),
        Def::Coupling => m.couplings().contains_key(name),
        Def::Contact => m.contacts().contains_key(name),
        Def::Tie => m.tie(name).is_some(),
        Def::Bond => m.bond(name).is_some(),
        Def::FluidDomain => m.fluid_domain(name).is_some(),
        Def::FluidRegion => m.fluid_region(name).is_some(),
        Def::Datum => m.datum(name).is_some(),
        Def::Partition => m.partitions().iter().any(|p| p.name == name),
    }
}

/// A definition as JSON (its command parameters' shape, with its name); `None` when it is gone.
pub fn definition(m: &Model, kind: Def, name: &str) -> Option<Value> {
    let v = match kind {
        // Kept in the model's own shape; as their commands take them.
        Def::SizeControl => Ok(size_params(m.size_controls().get(name)?)),
        Def::FaceMerge => Ok(merge_params(m.face_merges().iter().find(|f| f.name == name)?)),
        Def::FaceSplit => {
            let f = m.face_splits().iter().find(|f| f.name == name)?;
            Ok(json!({"face": {"body": f.body, "face": f.face}, "datum": f.datum}))
        }
        Def::Stitch => serde_json::to_value(m.stitches().iter().find(|f| f.name == name)?),
        Def::Defeature => serde_json::to_value(m.defeatures().iter().find(|f| f.name == name)?),
        Def::Midsurface => {
            let f = m.midsurfaces().iter().find(|f| f.name == name)?;
            let walls: Vec<Value> = f.walls.iter().map(|[a, b]| json!({"a": a, "b": b})).collect();
            Ok(json!({"name": f.name, "body": f.body, "max_thickness": f.max_thickness, "walls": walls}))
        }
        // What they are, not their values (a value per node, a cell per relaxed element): their
        // making commands' parameters that they keep.
        Def::InitialField => {
            let f = m.initial_field(name)?;
            Ok(json!({"quantity": f.kind(), "nodes": f.len(), "source": f.source()}))
        }
        Def::MeshPlan => {
            let p = m.mesh_plan(name)?;
            Ok(json!({"body": p.body, "layers": p.layers}))
        }
        Def::Relaxation => {
            let r = m.relaxation(name)?;
            Ok(json!({"bodies": r.bodies, "reapply": r.reapply}))
        }
        Def::Amplitude => serde_json::to_value(m.amplitude(name)?),
        Def::Mass => serde_json::to_value(m.mass(name)?),
        Def::Spring => serde_json::to_value(m.spring(name)?),
        Def::Connector => serde_json::to_value(m.connector(name)?),
        Def::Set => serde_json::to_value(m.sets().get(name)?),
        Def::Material => serde_json::to_value(m.materials().get(name)?),
        Def::Section => serde_json::to_value(m.sections().get(name)?),
        Def::Step => serde_json::to_value(m.step(name)?),
        Def::BoundaryCondition => serde_json::to_value(m.boundary_conditions().get(name)?),
        Def::Load => serde_json::to_value(m.loads().get(name)?),
        Def::ReferencePoint => serde_json::to_value(m.reference_points().get(name)?),
        Def::Coupling => serde_json::to_value(m.couplings().get(name)?),
        Def::Contact => serde_json::to_value(m.contacts().get(name)?),
        Def::Tie => serde_json::to_value(m.tie(name)?),
        Def::Bond => serde_json::to_value(m.bond(name)?),
        Def::FluidDomain => serde_json::to_value(m.fluid_domain(name)?),
        Def::FluidRegion => serde_json::to_value(m.fluid_region(name)?),
        Def::Datum => serde_json::to_value(m.datum(name)?),
        Def::Partition => serde_json::to_value(m.partitions().iter().find(|p| p.name == name)?),
    }
    .ok()?;
    let mut v = if v.is_object() { v } else { json!({"value": v}) };
    if let Some(o) = v.as_object_mut() {
        o.insert("name".into(), json!(name));
        // The amplitude a load or boundary condition follows is kept beside it in the model;
        // its edit form carries it, so an edit keeps it.
        let amplitude = match kind {
            Def::Load => m.load_amplitude(name),
            Def::BoundaryCondition => m.boundary_condition_amplitude(name),
            _ => None,
        };
        if let Some(a) = amplitude {
            o.insert("amplitude".into(), json!(a));
        }
    }
    Some(v)
}

/// `mesh.size.set`'s parameters for a size control (without its name).
fn size_params(c: &fieldcraft_model::SizeControl) -> Value {
    use fieldcraft_model::{Entity, SizeRegion};
    let region = match &c.region {
        // A control is on faces or on bodies (`mesh.size.set` takes one or the other).
        SizeRegion::Geometry(refs) if refs.iter().all(|r| matches!(r.entity, Entity::Body)) => {
            json!({"bodies": refs.iter().map(|r| r.body.clone()).collect::<Vec<_>>()})
        }
        SizeRegion::Geometry(refs) => json!({"faces": refs}),
        SizeRegion::Box { min, max } => json!({"box": {"min": min, "max": max}}),
        SizeRegion::Sphere { center, radius } => json!({"sphere": {"center": center, "radius": radius}}),
    };
    let mut v = region;
    v["size"] = json!(c.size);
    // A rate of its own goes with it, so editing the control keeps it.
    if let Some(g) = c.growth {
        v["growth"] = json!(g);
    }
    v
}

/// A face merge's parameters: `geometry.faces.merge`'s, or `geometry.face.absorb`'s for an absorb
/// (the face, and the neighbour it went into).
fn merge_params(f: &fieldcraft_model::FaceMerge) -> Value {
    match &f.into {
        Some(into) => {
            let face = f.faces.iter().find(|n| *n != into).cloned().unwrap_or_default();
            json!({"face": {"body": f.body, "face": face}, "into": into})
        }
        None => json!({"faces": f.faces.iter().map(|n| json!({"body": f.body, "face": n})).collect::<Vec<_>>()}),
    }
}

/// One row's look.
#[derive(Default)]
struct Row<'a> {
    depth: usize,
    /// Some(open) for rows that fold.
    fold: Option<bool>,
    /// Some(visible) for rows with an eye.
    eye: Option<bool>,
    icon: Option<&'static str>,
    /// A motion arrow over the icon's corner: a boundary condition that moves the part.
    moves: bool,
    /// A colour swatch instead of an icon (element kinds).
    swatch: Option<Color32>,
    label: &'a str,
    /// The label is a name someone gave (shown as typed, never translated).
    name: bool,
    /// Dim text after the label (a count). A row with an eye shows none; on the other rows the
    /// number sits centred under the eyes' column (`centred_number`).
    note: Option<String>,
    selected: bool,
    dim: bool,
    /// The top-level node the row is (`browser:node:<node>` in the kit's registry).
    node: Option<&'a str>,
}

/// What happened on a row.
#[derive(Default)]
struct RowResp {
    clicked: bool,
    double: bool,
    fold: bool,
    eye: bool,
    /// The row's response, for its context menu (`None` when the row was not drawn).
    response: Option<egui::Response>,
}

/// The rows in tree order, including those outside the scroll area's clip, and their actions.
#[derive(Default)]
struct Tree {
    rows: Vec<(egui::Id, Rect)>,
    actions: Vec<Act>,
    /// The definitions' rows in tree order, listed while Shift is held (for [`Act::Extend`]).
    defs: Vec<(Def, String)>,
    /// The centre of the eyes' column, from the first row drawn with an eye.
    eye_column: Option<f32>,
}

/// The keyboard-focused browser row in this egui context, used by workspace shortcuts.
const FOCUSED_ROW: &str = "fc_browser_focused_row";

pub(crate) fn has_keyboard_focus(ctx: &egui::Context, id: egui::Id) -> bool {
    ctx.data(|d| d.get_temp::<egui::Id>(egui::Id::unique(FOCUSED_ROW))) == Some(id)
}

impl Tree {
    fn record_row(&mut self, ui: &egui::Ui, id: egui::Id, rect: Rect, clipped: bool) {
        self.rows.push((id, rect));
        // A wheel scroll can clip the focused row. Keep its focus until the user moves it.
        if clipped && ui.memory(|m| m.has_focus(id)) {
            ui.interact(rect, id, Sense::focusable_noninteractive());
        }
    }

    fn navigate(&self, ui: &mut egui::Ui, accent: Color32) {
        let focused = ui.memory(|m| m.focused().filter(|_| ui.is_enabled() && m.allows_interaction(ui.layer_id())));
        let Some(index) = self.rows.iter().position(|(id, _)| Some(*id) == focused) else {
            ui.data_mut(|d| d.remove::<egui::Id>(egui::Id::unique(FOCUSED_ROW)));
            return;
        };

        let mut next = index;
        let mut handled = false;
        ui.input_mut(|input| {
            input.events.retain(|event| {
                let egui::Event::Key { key, pressed: true, modifiers, .. } = event else { return true };
                if modifiers.any() {
                    return true;
                }
                next = match key {
                    egui::Key::ArrowUp => next.saturating_sub(1),
                    egui::Key::ArrowDown => (next + 1).min(self.rows.len() - 1),
                    _ => return true,
                };
                handled = true;
                false
            });
        });

        let Some(&(id, rect)) = self.rows.get(next) else { return };
        if handled {
            // egui sets its spatial focus direction before the UI consumes the key.
            ui.memory_mut(|m| m.move_focus(egui::FocusDirection::None));
            if next != index {
                ui.memory_mut(|m| m.request_focus(id));
            }
            ui.scroll_to_rect_animation(rect, None, egui::style::ScrollAnimation::none());
            ui.ctx().request_repaint();
        }
        ui.data_mut(|d| d.insert_temp(egui::Id::unique(FOCUSED_ROW), id));
        if ui.is_rect_visible(rect) {
            ui.painter().rect_stroke(rect.shrink(0.5), 3.0, Stroke::new(1.0, accent), egui::StrokeKind::Inside);
        }
    }
}

/// Where the kit drew a row's label last frame, which decides whether its number fits under the
/// eyes' column (the label's start depends only on the row's depth and controls).
fn label_left_id(id: egui::Id) -> egui::Id {
    id.with("fc_label_left")
}

/// A row's number laid out to sit centred under the eyes' column, when the row has no eye and its
/// whole label clears the number. Otherwise the kit puts the number at the row's end, where it
/// cuts a long label short.
fn centred_number(ui: &egui::Ui, id: egui::Id, row: &Row, column: Option<f32>) -> Option<(f32, std::sync::Arc<egui::Galley>)> {
    let number = row.note.as_deref().filter(|n| row.eye.is_none() && !n.is_empty())?;
    let column = column?;
    let Some(left) = ui.data(|d| d.get_temp::<f32>(label_left_id(id))) else {
        // The label's start is known after this frame.
        ui.ctx().request_repaint();
        return None;
    };
    let k = solidcraft_theme::Tokens::get();
    let galley = ui.painter().layout_no_wrap(number.to_string(), FontId::proportional(k.font_small), k.text_dim);
    let text = if row.name { solidcraft_ui_text::bidi::visual(row.label).into_owned() } else { solidcraft_ui_text::tr_label(row.label).to_string() };
    let font = if row.selected { kit::type_face::semibold(k.font_label) } else { FontId::proportional(k.font_label) };
    let label = ui.painter().layout_no_wrap(text, font, k.text).size().x;
    (left + label + k.space_6 <= column - galley.size().x / 2.0).then_some((column, galley))
}

/// The kit's tree row.
fn draw_row(app: &mut ModelApp, ui: &mut egui::Ui, id: egui::Id, row: &Row, tree: &mut Tree) -> RowResp {
    let t = Tokens::get(app.ui.dark);
    let centred = centred_number(ui, id, row, tree.eye_column);
    let kit_row = kit::Row {
        depth: row.depth,
        fold: row.fold,
        eye: row.eye,
        eye_left: app.ui.browser_eye_left,
        icon: row.icon.unwrap_or(""),
        label: row.label,
        name: row.name,
        selected: row.selected,
        dim: row.dim,
        swatch: if row.icon.is_none() { row.swatch } else { None },
        count: if row.eye.is_some() || centred.is_some() { "" } else { row.note.as_deref().unwrap_or("") },
        ..Default::default()
    };
    let r = kit::tree_row(ui, id, &kit_row);
    if let Some(left) = r.label_left {
        ui.data_mut(|d| d.insert_temp(label_left_id(id), left));
    }
    if let Some(eye) = r.eye_at {
        tree.eye_column.get_or_insert(eye.x);
    }
    if let (Some((column, galley)), Some(rect)) = (centred, r.rect)
        && ui.is_rect_visible(rect)
    {
        let at = pos2(column - galley.size().x / 2.0, rect.center().y - galley.size().y / 2.0);
        ui.painter().with_clip_rect(ui.clip_rect().intersect(rect)).galley(at, galley, solidcraft_theme::Tokens::get().text_dim);
    }
    if let Some(rect) = r.rect {
        tree.record_row(ui, id, rect, r.resp.is_none());
        if let Some(node) = row.node {
            solidcraft_ui_registry::publish_handle(&format!("browser:node:{node}"), rect.left_center());
        }
    }
    let Some(resp) = r.resp else { return RowResp::default() };
    if resp.clicked_by(egui::PointerButton::Primary) {
        resp.request_focus();
    }
    if row.moves
        && let (Some(rect), Some(label_left)) = (r.rect, r.label_left)
    {
        // An arrow out of the icon's lower right corner, on a disc of the row's background. The
        // kit gives where the label starts; its 16 pt icon ends 5 pt before it (`tree_row`).
        let icon = Rect::from_min_size(pos2(label_left - 21.0, rect.center().y - 8.0), Vec2::splat(16.0));
        let c = icon.right_bottom() - vec2(3.0, 3.0);
        let k = solidcraft_theme::Tokens::get();
        let disc = if row.selected {
            solidcraft_theme::TabAccent::current(ui.ctx()).soft
        } else if r.hovered {
            k.hover
        } else {
            t.panel
        };
        ui.painter().circle_filled(c, 4.5, disc);
        let s = Stroke::new(1.4, t.accent);
        ui.painter().line_segment([c + vec2(-3.0, -3.0), c + vec2(2.5, 2.5)], s);
        ui.painter().line_segment([c + vec2(2.5, 2.5), c + vec2(-0.5, 2.5)], s);
        ui.painter().line_segment([c + vec2(2.5, 2.5), c + vec2(2.5, -0.5)], s);
    }
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, row.label));
    RowResp { clicked: r.clicked, double: r.double, fold: r.fold, eye: r.eye, response: Some(resp) }
}

/// A row for one item: its eye when the viewport draws it on its own, selection by a click and
/// its edit form by a double click (definitions, datums, partitions), and its menu by a right
/// click.
fn item_row(app: &mut ModelApp, ui: &mut egui::Ui, id: egui::Id, mut row: Row, target: Target, tree: &mut Tree) {
    row.name = true;
    if let Some(item) = crate::menu::view_item(app, &target) {
        row.eye = Some(app.session.shows(item.kind, &item.name));
    }
    match &target {
        Target::Def(kind, name) => row.selected = app.is_selected(*kind, name),
        Target::Seed(edge) => row.selected = app.selected_seed.as_ref() == Some(edge),
        Target::View(name) => row.selected = app.session.view.current.as_ref() == Some(name),
        _ => {}
    }
    let modifiers = ui.input(|i| i.modifiers);
    if modifiers.shift
        && let Target::Def(kind, name) = &target
    {
        tree.defs.push((*kind, name.clone()));
    }
    let mut r = draw_row(app, ui, id, &row, tree);
    if let Target::Def(Def::Set, name) = &target
        && let Some(why) = app.session.model.set(name).and_then(|s| s.stale.as_ref())
    {
        r.response = r.response.map(|resp| resp.backing_on_hover_text(format!("Stale: {why}. Rebuild it from geometry, or edit it")));
    }
    // A right click selects the row its menu acts on (another item's highlight would say the
    // menu is about that one).
    if r.response.as_ref().is_some_and(egui::Response::secondary_clicked) {
        tree.actions.push(Act::Focus(target.clone()));
    }
    if let Some(resp) = &r.response
        && kit::Menu::context_active(resp)
        && let Some(a) = kit::Menu::context_items(resp, &menu::items(app, &target)).as_ref().and_then(menu::picked)
    {
        tree.actions.push(Act::Menu(target.clone(), a));
    }
    if r.eye {
        tree.actions.push(Act::Menu(target, if row.eye == Some(true) { Action::Hide } else { Action::Show }));
    } else if (r.clicked || r.double)
        && (modifiers.shift || modifiers.command)
        && let Target::Def(kind, name) = &target
    {
        let (kind, name) = (*kind, name.clone());
        tree.actions.push(if modifiers.shift { Act::Extend(kind, name) } else { Act::Toggle(kind, name) });
    } else if r.double && matches!(target, Target::View(_)) {
        tree.actions.push(Act::Menu(target, Action::Restore));
    } else if (r.double || (r.clicked && target == Target::GlobalSize))
        && matches!(target, Target::Def(..) | Target::Seed(_) | Target::GlobalSize | Target::Render(_) | Target::RigidWall { .. })
    {
        tree.actions.push(Act::Menu(target, Action::Edit));
    } else if r.clicked {
        match target {
            Target::Def(kind, name) => tree.actions.push(Act::Select(kind, name)),
            Target::Seed(edge) => tree.actions.push(Act::SelectSeed(edge)),
            _ => {}
        }
    }
}

/// The definitions selected in the browser beside the selected one ([`ModelApp::selected`], whose
/// properties show). They hold only while `with` is that definition, so whatever selects another
/// one, or none, ends the selection of several.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlsoSelected {
    with: (Def, String),
    others: Vec<(Def, String)>,
}

impl AlsoSelected {
    /// Every definition selected with the primary one, to update them (a rename).
    pub(crate) fn each_mut(&mut self) -> impl Iterator<Item = &mut (Def, String)> {
        std::iter::once(&mut self.with).chain(self.others.iter_mut())
    }
}

impl ModelApp {
    fn others_selected(&self) -> &[(Def, String)] {
        match (&self.selected, &self.also_selected) {
            (Some(first), Some(also)) if also.with == *first => &also.others,
            _ => &[],
        }
    }

    /// Every definition selected in the browser, the one whose properties show first.
    pub fn selected_definitions(&self) -> Vec<(Def, String)> {
        let m = &self.session.model;
        self.selected.iter().chain(self.others_selected()).filter(|(kind, name)| kind.exists(m, name)).cloned().collect()
    }

    /// Whether definition `name` of `kind` is selected, alone or with others.
    pub(crate) fn is_selected(&self, kind: Def, name: &str) -> bool {
        self.selected.iter().chain(self.others_selected()).any(|(k, n)| *k == kind && n == name)
    }

    /// Select these definitions, the first one's properties shown (none deselects).
    pub(crate) fn select_definitions(&mut self, mut all: Vec<(Def, String)>) {
        let first = if all.is_empty() { None } else { Some(all.remove(0)) };
        self.select_definition(first.clone());
        self.also_selected = first.filter(|_| !all.is_empty()).map(|with| AlsoSelected { with, others: all });
    }

    /// A Ctrl+click: add `name` to the selected definitions (its properties show), or take it out.
    pub(crate) fn toggle_selected(&mut self, kind: Def, name: String) {
        let mut all = self.selected_definitions();
        let item = (kind, name);
        match all.iter().position(|x| *x == item) {
            Some(i) => drop(all.remove(i)),
            None => all.insert(0, item),
        }
        self.select_definitions(all);
    }

    /// A Shift+click: select every definition of `listed` (the rows in order) from the selected
    /// one to `name`. The selected one stays first, so another Shift+click starts from it again.
    fn extend_selected(&mut self, listed: &[(Def, String)], kind: Def, name: String) {
        let to = (kind, name);
        let at = |x: &(Def, String)| listed.iter().position(|l| l == x);
        let all = match (self.selected.clone(), at(&to)) {
            (Some(first), Some(b)) => match at(&first) {
                Some(a) => {
                    let between = listed.iter().skip(a.min(b)).take(a.abs_diff(b) + 1).filter(|x| **x != first).cloned();
                    std::iter::once(first.clone()).chain(between).collect()
                }
                None => vec![to],
            },
            _ => vec![to],
        };
        self.select_definitions(all);
    }
}

/// What the browser asks for after drawing (it cannot run commands while it borrows the model).
enum Act {
    Fold(String),
    Select(Def, String),
    /// Add the definition to the selection, or take it out (Ctrl+click).
    Toggle(Def, String),
    /// Select the definitions from the selected one to this one (Shift+click).
    Extend(Def, String),
    /// Select (or deselect) the seed on this edge.
    SelectSeed(fieldcraft_model::GeometryRef),
    /// Select the item a right click opened its menu on (nothing for an item that cannot be).
    Focus(Target),
    ShowResult(String),
    /// The interactive command of a workflow or imported result row.
    Start(&'static str),
    /// An item menu's entry, or an item's eye.
    Menu(Target, Action),
    /// Select these whole bodies in the view (a part, instance or assembly row).
    SelectBodies(Vec<String>),
    /// Run a command (a part's eye: `view.hide` or `view.show` of its bodies).
    Run(&'static str, Value),
}

/// A definition's icon in the tree, by what it is: thermal boundary conditions and loads carry
/// the heat icon (a temperature is no support), and a boundary condition that moves the part
/// (a non-zero prescribed displacement) its kind's icon with a motion arrow (`true`).
fn item_icon(m: &Model, kind: Def, name: &str) -> (&'static str, bool) {
    const HEAT: &str = "model.step.heat";
    match kind {
        Def::BoundaryCondition => match m.boundary_condition(name) {
            Some(bc) if bc.is_thermal() => (HEAT, false),
            Some(bc) => (kind.icon(), bc.drives()),
            None => (kind.icon(), false),
        },
        Def::Load => match m.loads().get(name) {
            Some(l) if l.is_thermal() || l.is_temperature() => (HEAT, false),
            _ => (kind.icon(), false),
        },
        // A step carries its procedure's icon, as its form's header does (#1586).
        Def::Step => (m.step(name).map_or(kind.icon(), |s| fieldcraft_engine::catalogue::procedure_icon(s.procedure.name())), false),
        _ => (kind.icon(), false),
    }
}

/// A seed in a few words: `8 exact`, `size 2.5 min, bias 4 end`, `face, 8 exact`.
fn seed_note(s: &fieldcraft_model::Seed) -> String {
    let what = match s.divisions {
        fieldcraft_model::Divisions::Count(n) => format!("{n}"),
        fieldcraft_model::Divisions::Size(h) => format!("size {h}"),
    };
    let bias = s.bias.map(|b| format!(", bias {} {}", b.ratio, json_name(&b.toward))).unwrap_or_default();
    let face = if s.on_face() { "face, " } else { "" };
    format!("{face}{what} {}{bias}", s.constraint.name())
}

fn json_name<T: serde::Serialize>(v: &T) -> String {
    serde_json::to_value(v).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default()
}

/// The browser card's default width (Settings keeps the one the user drags it to).
pub const WIDTH: f32 = 220.0;
/// How narrow and how wide the card may be dragged (the viewport keeps the rest).
pub(crate) const MIN_WIDTH: f32 = 170.0;
pub(crate) const MAX_WIDTH: f32 = 620.0;
/// How opaque the translucent card is (`UiState::browser_float`); the view shows through the rest.
pub(crate) const FLOAT_ALPHA: f32 = 0.4;

/// The card's width for a remembered one: held to its range, the default for a value that is not
/// a number.
pub(crate) fn width(remembered: f32) -> f32 {
    if remembered.is_finite() { remembered.clamp(MIN_WIDTH, MAX_WIDTH) } else { WIDTH }
}

/// The browser tree body rendered inside the shared `panel_runtime` host card: scrolls its rows
/// inside the allocated body rect and dispatches browser actions to `ModelApp`. Returns the rows'
/// height, which the card follows.
pub(crate) fn body(app: &mut ModelApp, ui: &mut egui::Ui) -> f32 {
    let mut tree = Tree::default();
    let k = solidcraft_theme::Tokens::get();
    // The card takes drags over all of its body (rows and the space below them), so none reaches
    // the view; registered first, the scroll area and the rows still take theirs.
    ui.interact(ui.max_rect(), egui::Id::unique("fc_browser_body"), Sense::drag());
    egui::ScrollArea::vertical()
        .id_salt("fc_browser_scroll")
        // The card is as tall as its rows (the kit sizes it from the height returned here); more
        // rows than the column holds scroll. A short column may leave the rows no height at all.
        .min_scrolled_height(0.0)
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Frame::NONE.inner_margin(egui::Margin::symmetric(k.space_4 as i8, 0)).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 0.0;
                rows(app, ui, &mut tree);
                tree.navigate(ui, Tokens::get(app.ui.dark).accent);
            });
        });
    for a in tree.actions {
        match a {
            Act::Fold(key) => {
                if !app.tree_open.remove(&key) {
                    app.tree_open.insert(key);
                }
            }
            Act::Select(kind, name) => {
                // Of several selected, a click leaves only its own.
                let again = app.others_selected().is_empty() && app.is_selected(kind, &name);
                app.select_definition((!again).then_some((kind, name)));
            }
            Act::Toggle(kind, name) => app.toggle_selected(kind, name),
            Act::Extend(kind, name) => app.extend_selected(&tree.defs, kind, name),
            Act::SelectSeed(edge) => {
                if app.selected_seed.as_ref() == Some(&edge) {
                    app.selected_seed = None;
                } else {
                    app.select_seed(edge);
                }
            }
            Act::Focus(target) => match target {
                // The menu of one of several selected acts on them all.
                Target::Def(kind, name) if app.is_selected(kind, &name) && !app.others_selected().is_empty() => {}
                Target::Def(kind, name) => app.select_definition(Some((kind, name))),
                Target::Seed(edge) => app.select_seed(edge),
                Target::Part { bodies, .. } => {
                    app.select_definition(None);
                    menu::select_bodies(app, bodies);
                }
                _ => app.select_definition(None),
            },
            Act::Menu(target, action) => menu::apply(app, target, action),
            Act::ShowResult(step) => {
                let (command, params) = show_result(&app.session, &step);
                // Errors show in the status bar.
                let _ = app.run(command, params);
            }
            Act::Start(command) => {
                // A command that cannot run yet says why in the status bar.
                let _ = app.start(command);
            }
            Act::SelectBodies(bodies) => menu::select_bodies(app, bodies),
            Act::Run(command, params) => {
                // Errors show in the status bar.
                let _ = app.run(command, params);
            }
        }
    }
    // The rows' own extent: each row allocates its height whether it is in view or not, so the
    // card's measure never depends on the room the card was given.
    tree.rows.first().zip(tree.rows.last()).map_or(0.0, |((_, first), (_, last))| last.bottom() - first.top())
}

/// The Browser panel's `ContentSlot::Title` inside `panel_runtime`: the title alone; the tree's
/// rows carry the counts.
pub(crate) fn header_title(ui: &mut egui::Ui) {
    let k = solidcraft_theme::Tokens::get();
    let rect = ui.max_rect();
    if !rect.is_positive() {
        return;
    }
    let painter = ui.painter();
    let title = painter.layout_no_wrap(solidcraft_ui_text::tr("panel.browser").into(), kit::type_face::semibold(k.font_heading), k.form_ink);
    painter.galley(pos2(rect.left(), rect.center().y - title.size().y / 2.0), title, k.form_ink);
}

/// One item row of the tree: what it is (its menu's target) and how it reads.
#[derive(Clone, Debug, PartialEq)]
struct Item {
    target: Target,
    icon: &'static str,
    label: String,
    /// Dim text after the label.
    note: Option<String>,
    /// Shown dim (suppressed).
    dim: bool,
    /// A boundary condition that moves the part ([`Row::moves`]).
    moves: bool,
}

impl Item {
    fn new(target: Target, icon: &'static str, label: impl Into<String>, note: Option<String>) -> Item {
        Item { target, icon, label: label.into(), note, dim: false, moves: false }
    }

    /// A definition of the model, with its kind's icon.
    fn def(m: &Model, kind: Def, name: &str, note: Option<String>) -> Item {
        let (icon, moves) = item_icon(m, kind, name);
        Item { moves, ..Item::new(Target::Def(kind, name.to_string()), icon, name, note) }
    }

    fn draw(self, app: &mut ModelApp, ui: &mut egui::Ui, depth: usize, tree: &mut Tree) {
        let id = egui::Id::unique(("fc_row_item", &self.target));
        let row = Row { depth, icon: Some(self.icon), moves: self.moves, label: &self.label, note: self.note, dim: self.dim, ..Default::default() };
        item_row(app, ui, id, row, self.target, tree);
    }
}

/// A body mesh under Mesh, or an element-kind total for elements without a body.
pub(crate) struct MeshRow {
    body: Option<String>,
    label: String,
    kind: Option<ElementKind>,
    count: usize,
}

fn mesh_rows(model: &Model) -> Vec<MeshRow> {
    let tags = model.classification();
    let mut bodies = BTreeMap::<&str, BTreeMap<ElementKind, usize>>::new();
    let mut unassigned = BTreeMap::new();
    for (label, element) in model.elements() {
        let region = tags.elements().get(label).and_then(|t| t.region).and_then(|r| tags.entity(r));
        let counts = match region {
            Some(region) => bodies.entry(&region.body).or_default(),
            None => &mut unassigned,
        };
        *counts.entry(element.kind).or_default() += 1;
    }
    let mut rows = Vec::new();
    for (body, counts) in bodies {
        let kinds: Vec<_> = ElementKind::ALL.into_iter().filter(|k| counts.contains_key(k)).collect();
        let kind = match kinds.as_slice() {
            [only] => Some(*only),
            _ => None,
        };
        let names: Vec<_> = kinds.iter().map(|k| k.name()).collect();
        rows.push(MeshRow { body: Some(body.to_string()), label: format!("{} · {body}", names.join(" + ")), kind, count: counts.values().sum() });
    }
    for kind in ElementKind::ALL {
        if let Some(&count) = unassigned.get(&kind) {
            rows.push(MeshRow { body: None, label: kind.name().to_string(), kind: Some(kind), count });
        }
    }
    rows
}

/// What Geometry lists under the design: datum planes, axes and points, the partitions in the
/// order they cut, then what is kept for meshing only: face merges and absorbs, face splits,
/// stitches, defeatures and midsurfaces.
fn geometry_items(m: &Model) -> Vec<Item> {
    let mut out = Vec::new();
    for (n, d) in m.datums() {
        let kind = d.kind();
        let icon = match kind {
            "axis" => "geometry.datum.axis",
            "point" => "geometry.datum.point",
            _ => "geometry.datum",
        };
        let off = m.datum_suppressed(n);
        let note = if off { format!("{kind} · suppressed") } else { kind.into() };
        out.push(Item { dim: off, ..Item::new(Target::Def(Def::Datum, n.clone()), icon, n, Some(note)) });
    }
    for p in m.partitions() {
        let off = !m.partition_cuts(p);
        let note = if off { format!("by {} · suppressed", p.datum) } else { format!("by {}", p.datum) };
        out.push(Item { dim: off, ..Item::new(Target::Def(Def::Partition, p.name.clone()), "geometry.partition", &p.name, Some(note)) });
    }
    for f in m.face_merges() {
        let note = match &f.into {
            Some(into) => format!("{} · absorbed into {into}", f.body),
            None => format!("{} · {} faces", f.body, f.faces.len()),
        };
        out.push(Item::def(m, Def::FaceMerge, &f.name, Some(note)));
    }
    for f in m.face_splits() {
        out.push(Item::def(m, Def::FaceSplit, &f.name, Some(format!("{} · by {}", f.body, f.datum))));
    }
    for f in m.stitches() {
        out.push(Item::def(m, Def::Stitch, &f.name, Some(format!("on {}", f.surface))));
    }
    for f in m.defeatures() {
        let n = f.features.len();
        out.push(Item::def(m, Def::Defeature, &f.name, Some(format!("{n} feature{}", if n == 1 { "" } else { "s" }))));
    }
    for f in m.midsurfaces() {
        let walls = crate::feature_graph::plural(f.walls.len(), "wall", "walls");
        out.push(Item::def(m, Def::Midsurface, &f.name, Some(format!("{} · {walls}", f.body))));
    }
    out
}

/// What Mesh lists after the seeds: the local size controls, by where they apply, the saved
/// mesh plans, by body, and the relaxation fields.
fn mesh_items(m: &Model) -> Vec<Item> {
    use fieldcraft_model::{Entity, SizeRegion};
    let mut out: Vec<Item> = m
        .size_controls()
        .iter()
        .map(|(n, c)| {
            let on = match &c.region {
                SizeRegion::Geometry(refs) if refs.iter().all(|r| matches!(r.entity, Entity::Body)) => "bodies",
                SizeRegion::Geometry(_) => "faces",
                SizeRegion::Box { .. } => "box",
                SizeRegion::Sphere { .. } => "sphere",
            };
            Item::def(m, Def::SizeControl, n, Some(on.into()))
        })
        .collect();
    out.extend(m.mesh_plans().iter().map(|(n, p)| Item::def(m, Def::MeshPlan, n, Some(format!("for {}", p.body)))));
    out.extend(m.relaxations().iter().map(|(n, r)| {
        let note = if r.bodies.is_empty() { None } else { Some(format!("on {}", r.bodies.join(", "))) };
        Item::def(m, Def::Relaxation, n, note)
    }));
    out
}

/// The definition groups below Mesh: key, label and the kinds each lists.
const GROUPS: [(&str, &str, &[Def]); 7] = [
    ("materials", "Materials", &[Def::Material]),
    ("sets", "Sets", &[Def::Set]),
    ("sections", "Sections", &[Def::Section]),
    ("fluids", "Fluid Domains", &[Def::FluidDomain, Def::FluidRegion]),
    (
        "interactions",
        "Interactions",
        &[Def::ReferencePoint, Def::Coupling, Def::Contact, Def::Tie, Def::Bond, Def::Spring, Def::Connector, Def::Mass],
    ),
    // The amplitudes are listed with the loads and boundary conditions they scale (#1587).
    ("loads", "Loads & BCs", &[Def::BoundaryCondition, Def::Load, Def::InitialField, Def::Amplitude]),
    ("steps", "Steps", &[Def::Step]),
];

/// How many items the browser lists under the group `key` (`loads`, `interactions`…).
pub(crate) fn group_len(m: &Model, key: &str) -> usize {
    GROUPS.iter().find(|(k, ..)| *k == key).map_or(0, |(k, _, kinds)| group_items(m, k, kinds).len())
}

/// What a definition group lists: its kinds' definitions, and under Interactions the rigid
/// walls of the explicit steps (`Rigid wall on front (Impact)`), each its own item.
fn group_items(m: &Model, key: &str, kinds: &[Def]) -> Vec<Item> {
    let mut out: Vec<Item> = Vec::new();
    for kind in kinds {
        for name in kind.names(m) {
            let note = match kind {
                Def::Set => m.set(&name).and_then(|s| s.stale.as_ref()).map(|_| "stale".to_string()),
                Def::Spring => m.spring(&name).map(|s| s.kind().to_string()),
                Def::Connector => m.connector(&name).map(|c| c.kind.label().to_string()),
                Def::InitialField => m.initial_field(&name).map(|f| format!("initial {}", f.kind())),
                _ => None,
            };
            out.push(Item::def(m, *kind, &name, note));
        }
    }
    if key == "interactions" {
        for s in m.steps() {
            if let fieldcraft_model::Procedure::ExplicitDynamic(e) = &s.procedure {
                for (index, w) in e.rigid_walls.iter().enumerate() {
                    let target = Target::RigidWall { step: s.name.clone(), index };
                    out.push(Item::new(target, "interaction.rigid_wall", format!("Rigid wall on {} ({})", w.set, s.name), None));
                }
            }
        }
    }
    out
}

/// What Results lists after the solved steps: the saved views and the renders made from them.
fn saved_items(app: &ModelApp) -> Vec<Item> {
    let view = &app.session.view;
    let views = view.views.iter().map(|v| {
        let note = (view.current.as_deref() == Some(v.name.as_str())).then(|| "shown".to_string());
        Item::new(Target::View(v.name.clone()), "ui.views", &v.name, note)
    });
    let renders =
        view.renders.iter().map(|r| Item::new(Target::Render(r.name.clone()), "results.export.vtu", &r.name, Some(format!("of {}", r.view))));
    views.chain(renders).collect()
}

/// Each body's elements, and the elements on no body.
fn body_meshes(rows: &[MeshRow]) -> (BTreeMap<String, PartMesh>, Option<PartMesh>) {
    let mut bodies = BTreeMap::new();
    let mut loose = None;
    for r in rows {
        let m = PartMesh { count: r.count, kind: r.kind };
        match &r.body {
            Some(b) => {
                bodies.insert(b.clone(), m);
            }
            None => loose = Some(PartMesh::join(loose, m)),
        }
    }
    (bodies, loose)
}

/// The document's name for a part that is a mesh read without a design: its file's stem, else the
/// sample it was opened as.
fn document_name(session: &fieldcraft_engine::Session) -> String {
    let stem = session.path.as_deref().and_then(|p| std::path::Path::new(p).file_stem()).and_then(|s| s.to_str());
    stem.or(session.sample).unwrap_or("Untitled").to_string()
}

/// The mesh rows of the model as it is, kept until the model changes.
fn fresh_mesh_rows(app: &mut ModelApp) -> Arc<[MeshRow]> {
    let revision = app.session.revision();
    if app.mesh_rows.0 != Some(revision) {
        app.mesh_rows = (Some(revision), mesh_rows(&app.session.model).into());
    }
    Arc::clone(&app.mesh_rows.1)
}

/// The parts and assemblies Geometry lists, from the kept mesh rows when they are the model's.
pub(crate) fn parts_of(app: &ModelApp) -> Parts {
    let rows: Arc<[MeshRow]> =
        if app.mesh_rows.0 == Some(app.session.revision()) { Arc::clone(&app.mesh_rows.1) } else { mesh_rows(&app.session.model).into() };
    let (meshes, loose) = body_meshes(&rows);
    let session = &app.session;
    let design = session.design.as_deref();
    let bodies: Vec<String> = design.map(|d| d.bodies.iter().map(|b| b.name.clone()).collect()).unwrap_or_default();
    let name = design.map_or_else(|| document_name(session), |d| d.name.clone());
    Parts::build(&parts::Source { name: &name, bodies: &bodies, instances: session.model.instances(), meshes: &meshes, loose })
}

/// The whole bodies in the view's selection.
pub(crate) fn selected_bodies(app: &ModelApp) -> BTreeSet<&str> {
    app.pick
        .selection
        .items()
        .iter()
        .filter_map(|i| match i {
            crate::selection::Item::Geometry(g) if g.entity == fieldcraft_model::Entity::Body => Some(g.body.as_str()),
            _ => None,
        })
        .collect()
}

fn eye_flag<'u>(state: &'u mut crate::UiState, group: &str) -> Option<&'u mut bool> {
    match group {
        "loads" => Some(&mut state.show_loads),
        "interactions" => Some(&mut state.show_interactions),
        _ => None,
    }
}

/// The `view.hide`/`view.show` items of whole bodies.
fn body_items(bodies: &[String]) -> Value {
    json!({"items": bodies.iter().map(|b| json!({"kind": "body", "name": b})).collect::<Vec<_>>()})
}

/// Geometry's parts and assemblies: each row folds (assemblies start open, parts closed), its eye
/// hides its bodies, and a click selects them; body rows are the bodies' own item rows.
fn part_rows(app: &mut ModelApp, ui: &mut egui::Ui, parts: &Parts, tree: &mut Tree) {
    let selected: BTreeSet<String> = selected_bodies(app).into_iter().map(str::to_string).collect();
    let selected: BTreeSet<&str> = selected.iter().map(String::as_str).collect();
    // Rows below a closed row are skipped down to its depth.
    let mut closed: Option<usize> = None;
    for n in &parts.nodes {
        if closed.is_some_and(|d| n.depth > d) {
            continue;
        }
        closed = None;
        let depth = 2 + n.depth;
        if n.kind == Kind::Body {
            let row = Row { depth, icon: Some("geometry.bodies"), label: &n.label, dim: n.dim, ..Default::default() };
            item_row(app, ui, egui::Id::unique(("fc_row_body", &n.key)), row, Target::Body(n.label.clone()), tree);
            continue;
        }
        let open = n.folds && (n.open_default != app.tree_open.contains(&n.key));
        if n.folds && !open {
            closed = Some(n.depth);
        }
        let shown = menu::part_shown(app, &n.bodies);
        let row = Row {
            depth,
            fold: n.folds.then_some(open),
            eye: (!n.bodies.is_empty()).then_some(shown),
            icon: Some("assembly.instance"),
            label: &n.label,
            name: true,
            selected: parts::covers(n, &selected),
            dim: n.dim,
            ..Default::default()
        };
        let id = egui::Id::unique(("fc_row_part", &n.key));
        let r = draw_row(app, ui, id, &row, tree);
        let instance = if n.kind == Kind::Instance { n.instance.clone() } else { None };
        let target = Target::Part { label: n.label.clone(), bodies: n.bodies.clone(), component: n.component.clone(), instance };
        // The keys its menu shows act on the focused row.
        if ui.memory(|m| m.has_focus(id)) {
            let key = |k| ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, k));
            let has_bodies = !n.bodies.is_empty();
            let action = if has_bodies && key(egui::Key::H) {
                Some(if shown { Action::Hide } else { Action::Show })
            } else if has_bodies && key(egui::Key::I) {
                Some(Action::Isolate)
            } else if has_bodies && key(egui::Key::F) {
                Some(Action::FitPart)
            } else if n.component.is_some() && key(egui::Key::F2) {
                Some(Action::Rename)
            } else {
                None
            };
            if let Some(a) = action {
                tree.actions.push(Act::Menu(target.clone(), a));
            }
        }
        // A right click selects the part its menu acts on.
        if r.response.as_ref().is_some_and(egui::Response::secondary_clicked) {
            tree.actions.push(Act::Focus(target.clone()));
        }
        if let Some(resp) = &r.response
            && kit::Menu::context_active(resp)
            && let Some(a) = kit::Menu::context_items(resp, &menu::items(app, &target)).as_ref().and_then(menu::picked)
        {
            tree.actions.push(Act::Menu(target, a));
        }
        if r.eye {
            tree.actions.push(Act::Run(if shown { "view.hide" } else { "view.show" }, body_items(&n.bodies)));
        } else if r.fold {
            tree.actions.push(Act::Fold(n.key.clone()));
        } else if r.clicked && !n.bodies.is_empty() {
            tree.actions.push(Act::SelectBodies(n.bodies.clone()));
        }
    }
}

/// A meshed part's row under Mesh: its elements; a one-body part's row is its body mesh's item.
fn part_mesh_row(app: &mut ModelApp, ui: &mut egui::Ui, part: &parts::Node, mesh: PartMesh, tree: &mut Tree) {
    let t = Tokens::get(app.ui.dark);
    let row = Row {
        depth: 2,
        label: &part.label,
        name: true,
        swatch: mesh.kind.map(|kind| t.element(kind)),
        icon: mesh.kind.is_none().then_some("mesh.tet.generate"),
        note: Some(fieldcraft_engine::thousands(mesh.count)),
        dim: part.dim,
        ..Default::default()
    };
    let id = egui::Id::unique(("fc_row_part_mesh", &part.key));
    match part.bodies.as_slice() {
        [body] => item_row(app, ui, id, row, Target::Mesh(body.clone()), tree),
        _ => {
            draw_row(app, ui, id, &row, tree);
            // Each body's mesh below, with its own menu (Delete Mesh, quality, export).
            for mesh in Arc::clone(&app.mesh_rows.1).iter().filter(|m| m.body.as_ref().is_some_and(|b| part.bodies.contains(b))) {
                mesh_row(app, ui, mesh, 3, tree);
            }
        }
    }
}

/// A mesh's row at `depth`: a body's mesh with its menu, or the elements of one kind on no body.
fn mesh_row(app: &mut ModelApp, ui: &mut egui::Ui, mesh: &MeshRow, depth: usize, tree: &mut Tree) {
    let t = Tokens::get(app.ui.dark);
    let row = Row {
        depth,
        label: &mesh.label,
        swatch: mesh.kind.map(|kind| t.element(kind)),
        icon: mesh.kind.is_none().then_some("geometry.import.mesh"),
        note: Some(mesh.count.to_string()),
        ..Default::default()
    };
    if let Some(body) = &mesh.body {
        item_row(app, ui, egui::Id::unique(("fc_row_body_mesh", body)), row, Target::Mesh(body.clone()), tree);
    } else {
        draw_row(app, ui, egui::Id::unique(("fc_row_kind", &mesh.label)), &row, tree);
    }
}

fn rows(app: &mut ModelApp, ui: &mut egui::Ui, tree: &mut Tree) {
    let open = |app: &ModelApp, key: &str| app.tree_open.contains(key);
    fresh_mesh_rows(app);
    let parts = parts_of(app);
    // Geometry.
    if holds(app, "geometry") {
        let surfaces: Vec<String> = app.session.surfaces.iter().map(|s| s.name.clone()).collect();
        let r = draw_row(
            app,
            ui,
            egui::Id::unique("fc_row_geometry"),
            &Row {
                depth: 1,
                fold: Some(open(app, "geometry")),
                eye: Some(app.ui.show_geometry),
                icon: Some("geometry.open"),
                label: "Geometry",
                node: Some("geometry"),
                ..Default::default()
            },
            tree,
        );
        if r.eye {
            app.ui.show_geometry = !app.ui.show_geometry;
        } else if r.fold || r.clicked {
            tree.actions.push(Act::Fold("geometry".into()));
        }
        if open(app, "geometry") {
            part_rows(app, ui, &parts, tree);
            for (i, s) in surfaces.iter().enumerate() {
                let row = Row { depth: 2, icon: Some("geometry.import.mesh"), label: s, ..Default::default() };
                item_row(app, ui, egui::Id::unique(("fc_row_surface", i)), row, Target::Surface(s.clone()), tree);
            }
            for item in geometry_items(&app.session.model) {
                item.draw(app, ui, 2, tree);
            }
        }
    }
    // Mesh.
    if holds(app, "mesh") {
        let r = draw_row(
            app,
            ui,
            egui::Id::unique("fc_row_mesh"),
            &Row {
                depth: 1,
                fold: Some(open(app, "mesh")),
                eye: Some(app.ui.show_mesh),
                icon: Some("mesh.tet.generate"),
                label: "Mesh",
                node: Some("mesh"),
                ..Default::default()
            },
            tree,
        );
        if r.eye {
            app.ui.show_mesh = !app.ui.show_mesh;
        } else if r.fold {
            tree.actions.push(Act::Fold("mesh".into()));
        } else if r.clicked {
            // A click shows how the mesh was made (#343) and opens the node; again, deselects it.
            if app.selected_mesh {
                app.selected_mesh = false;
            } else {
                app.select_mesh();
            }
            if !open(app, "mesh") {
                tree.actions.push(Act::Fold("mesh".into()));
            }
        }
        if open(app, "mesh") {
            let r = draw_row(
                app,
                ui,
                egui::Id::unique("fc_row_nodes"),
                &Row { depth: 2, eye: Some(app.ui.show_nodes), icon: Some("mesh.node.add"), label: "Nodes", ..Default::default() },
                tree,
            );
            if r.eye {
                app.ui.show_nodes = !app.ui.show_nodes;
            }
            // Several parts: one row per meshed part, its bodies' meshes below it (a part of one
            // body is its mesh); the bodies they cover are not listed again.
            let mut covered = BTreeSet::new();
            if parts.parts > 1 {
                for part in parts.part_rows() {
                    if let Some(mesh) = part.mesh {
                        covered.extend(part.bodies.iter().cloned());
                        part_mesh_row(app, ui, part, mesh, tree);
                    }
                }
            }
            for mesh in Arc::clone(&app.mesh_rows.1).iter().filter(|m| m.body.as_ref().is_none_or(|b| !covered.contains(b))) {
                mesh_row(app, ui, mesh, 2, tree);
            }
            // Seeds on edges and faces: a click selects the seed (its properties on the right) and its
            // edge or face in the viewport; a double click or the menu edits or deletes it.
            let seeds: Vec<(fieldcraft_model::GeometryRef, String)> =
                app.session.model.seeds().iter().map(|s| (s.on.clone(), seed_note(s))).collect();
            if !seeds.is_empty() {
                let r = draw_row(
                    app,
                    ui,
                    egui::Id::unique("fc_row_seeds"),
                    &Row {
                        depth: 2,
                        fold: Some(open(app, "seeds")),
                        icon: Some("mesh.seed.edge"),
                        label: "Seeds",
                        note: Some(format!("{}", seeds.len())),
                        ..Default::default()
                    },
                    tree,
                );
                if r.fold || r.clicked {
                    tree.actions.push(Act::Fold("seeds".into()));
                }
                if open(app, "seeds") {
                    for (i, (edge, note)) in seeds.into_iter().enumerate() {
                        let label = format!("{} · {}", edge.body, edge.entity.name().unwrap_or_default());
                        let row = Row { depth: 3, icon: Some("mesh.seed.edge"), label: &label, note: Some(note), ..Default::default() };
                        item_row(app, ui, egui::Id::unique(("fc_row_seed", i)), row, Target::Seed(edge), tree);
                    }
                }
            }
            // The global size: a click or its menu's Edit opens its form; Delete clears it.
            if let Some(size) = app.session.model.global_size() {
                let note = fieldcraft_model::units::Quantity::Length.format(size, app.session.units()).unwrap_or_default();
                let row = Row { depth: 2, icon: Some("mesh.size.global"), label: "Global size", note: Some(note), ..Default::default() };
                item_row(app, ui, egui::Id::unique("fc_row_global_size"), row, Target::GlobalSize, tree);
            }
            for item in mesh_items(&app.session.model) {
                item.draw(app, ui, 2, tree);
            }
        }
    }
    // Definitions.
    for (key, label, kinds) in GROUPS {
        if !holds(app, key) {
            continue;
        }
        let items = group_items(&app.session.model, key, kinds);
        let icon = kinds.first().map(|k| k.icon());
        let eye = eye_flag(&mut app.ui, key).map(|v| *v);
        let r = draw_row(
            app,
            ui,
            egui::Id::unique(("fc_row_group", key)),
            &Row {
                depth: 1,
                fold: Some(open(app, key)),
                eye,
                icon,
                label,
                node: Some(key),
                note: Some(format!("{}", items.len())),
                dim: items.is_empty(),
                ..Default::default()
            },
            tree,
        );
        if r.eye
            && let Some(v) = eye_flag(&mut app.ui, key)
        {
            *v = !*v;
        } else if r.fold || r.clicked {
            tree.actions.push(Act::Fold(key.into()));
        }
        if open(app, key) {
            for item in items {
                item.draw(app, ui, 2, tree);
            }
        }
    }
    // Results.
    if holds(app, "results") {
        let steps: Vec<(String, bool)> = app.session.result_steps().map(|(n, c)| (n.to_string(), c)).collect();
        let imported = app.session.external_results().map(|s| s.frames.len());
        let count = steps.len() + usize::from(imported.is_some());
        let external_shown = fieldcraft_engine::external_view::visible(&app.session).is_some();
        let displayed = app.session.results_view.as_ref().filter(|_| !external_shown).map(|v| v.step.clone());
        let r = draw_row(
            app,
            ui,
            egui::Id::unique("fc_row_results"),
            &Row {
                depth: 1,
                fold: Some(open(app, "results")),
                icon: Some("results.contour"),
                label: "Results",
                node: Some("results"),
                note: Some(count.to_string()),
                dim: count == 0,
                ..Default::default()
            },
            tree,
        );
        if r.fold || r.clicked {
            tree.actions.push(Act::Fold("results".into()));
        }
        if open(app, "results") {
            for (step, current) in steps {
                let label = if current { step.clone() } else { format!("{step} (stale)") };
                let selected = displayed.as_deref() == Some(step.as_str());
                let r = draw_row(
                    app,
                    ui,
                    egui::Id::unique(("fc_row_result", &step)),
                    &Row { depth: 2, icon: Some(show_result(&app.session, &step).0), label: &label, selected, dim: !current, ..Default::default() },
                    tree,
                );
                if r.clicked {
                    tree.actions.push(Act::ShowResult(step));
                }
            }
            if let Some(frames) = imported {
                let note = Some(format!("{frames} {}", if frames == 1 { "frame" } else { "frames" }));
                let row = Row {
                    depth: 2,
                    icon: Some("results.import.vtu"),
                    label: "Imported results",
                    note,
                    selected: external_shown,
                    ..Default::default()
                };
                let r = draw_row(app, ui, egui::Id::unique("fc_row_external_results"), &row, tree);
                if let Some(resp) = r.response {
                    app.place("browser/external_results", resp.rect);
                }
                if r.clicked {
                    tree.actions.push(Act::Start("results.external.view"));
                }
            }
            for item in saved_items(app) {
                item.draw(app, ui, 2, tree);
            }
        }
    }
}

/// What opening a solved step's row shows: its deformed shape when the result has displacements, else its first look's
/// contour (a flow's vorticity or speed, a heat step's temperature), as `ResultsView::for_result` picks it.
fn show_result(session: &fieldcraft_engine::Session, step: &str) -> (&'static str, Value) {
    match session.latest_result(step) {
        Some((r, _)) if !r.kind().has_displacements() => {
            let field = fieldcraft_engine::results::ResultsView::for_result(r, &session.model).contour;
            ("results.contour", json!({"step": step, "field": field.map_or("none", |f| f.id())}))
        }
        _ => ("results.deformed", json!({"step": step})),
    }
}
#[cfg(test)]
pub(crate) mod tests {
    use egui::Pos2;
    use fieldcraft_engine::Session;

    use super::*;

    /// A fluid region is listed in the Fluid Domains group by its name, counted and edited as its own kind.
    /// Opening a solved finite-volume step's row shows its vorticity contour, a command that runs, never the deformed
    /// shape it has none of.
    #[test]
    fn a_flow_steps_row_opens_its_contour() {
        let mut app = ModelApp::new(crate::results::tests::solved_fv_channel([8, 4, 1]));
        let (command, params) = show_result(&app.session, "Flow");
        assert_eq!((command, params["field"].as_str()), ("results.contour", Some("vorticity")));
        app.run(command, params).unwrap();
    }

    #[test]
    fn a_fluid_region_is_listed_in_the_fluid_domains_group() {
        let mut app = ModelApp::new(Session::default());
        let air = fieldcraft_model::Material {
            density: Some(1.2),
            fluid: Some(fieldcraft_model::Fluid::Newtonian { viscosity: 1.8e-5 }),
            ..Default::default()
        };
        app.session.model.add_material("Air", air).unwrap();
        let region: fieldcraft_model::FluidRegion = serde_json::from_value(json!({"material": "Air"})).unwrap();
        app.session.model.add_fluid_region("Wake", region).unwrap();
        assert_eq!(Def::FluidRegion.names(&app.session.model), ["Wake"]);
        assert_eq!(Def::FluidRegion.count(&app.session.model), 1);
        assert_eq!(Def::FluidRegion.command("edit"), "model.fluid_region.edit");
        let (_, kinds) = GROUPS.iter().find(|(key, ..)| *key == "fluids").map(|(_, _, kinds)| ((), *kinds)).unwrap();
        assert!(kinds.contains(&Def::FluidRegion));
        assert_eq!(group_items(&app.session.model, "fluids", kinds).len(), 1);
    }

    /// The impact sample (an explicit step with a rigid wall) holding one of every other kind
    /// the browser lists: a point mass, a spring, a size control, a face merge and an absorb, a
    /// face split, a stitch, a defeature, a midsurface, a saved view and a render of it.
    pub(crate) fn every_kind() -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::impact_mesh()).unwrap();
        app.run("model.mass.create", json!({"name": "motor", "target": {"set": "tip"}, "mass": 2.5})).unwrap();
        app.run(
            "model.spring.create",
            json!({"name": "mount", "type": "spring", "stiffness": 1000, "first": {"set": "tip"}, "direction": {"dof": 1}}),
        )
        .unwrap();
        app.run("model.connector.create", json!({"name": "pin", "kind": "bushing", "first": {"set": "tip"}, "stiffness": [100, 0, 0, 0, 0, 0]}))
            .unwrap();
        app.run("mesh.size.set", json!({"name": "Fine", "size": 1, "box": {"min": [0, 0, 0], "max": [10, 10, 10]}})).unwrap();
        app.run("geometry.datum", json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        // Merges, splits, stitches, defeatures and midsurfaces need a design or a surface to be made by their
        // commands; the model keeps them by name, as a model file read back would.
        let m = &mut app.session.model;
        let merge = |name: &str, faces: [&str; 2], into: Option<&str>| fieldcraft_model::FaceMerge {
            name: name.into(),
            body: "Base".into(),
            faces: faces.map(str::to_string).to_vec(),
            into: into.map(str::to_string),
        };
        m.add_face_merge(merge("Fillet", ["F3:blend#0", "F3:blend#1"], None)).unwrap();
        m.add_face_merge(merge("Sliver", ["F4:side#2", "F1:+z"], Some("F1:+z"))).unwrap();
        m.add_face_split(fieldcraft_model::FaceSplit { name: "Band".into(), body: "Base".into(), face: "F1:+z".into(), datum: "Mid".into() })
            .unwrap();
        m.add_stitch(fieldcraft_model::Stitch { name: "Gaps".into(), surface: "Mesh1".into(), tolerance: 0.05 }).unwrap();
        m.set_defeature(fieldcraft_model::Defeature { name: "Small".into(), features: vec![3, 7] }).unwrap();
        let walls = vec![["F1:+z".to_string(), "F1:-z".to_string()]];
        m.set_midsurface(fieldcraft_model::Midsurface { name: "Thin".into(), body: "Base".into(), walls, max_thickness: 0.004 }).unwrap();
        let warm = fieldcraft_model::InitialField::Temperature { values: [(1, 300.0)].into(), source: "moulding.fieldcraft".into() };
        m.set_initial_field("Warm", warm).unwrap();
        m.set_relaxation("Relax1", fieldcraft_model::Relaxation { bodies: vec!["Base".into()], cells: Vec::new(), reapply: false }).unwrap();
        let plan = json!({"body": "Base", "size": 2.0, "layers": 2, "mesher": "sweep"});
        m.set_mesh_plan("Plan-Base", serde_json::from_value(plan).unwrap()).unwrap();
        let ramp = json!({"name": "Ramp", "type": "tabular", "points": [{"time": 0, "value": 0}, {"time": 1, "value": 1}]});
        app.run("model.amplitude.create", ramp).unwrap();
        app.run("view.save", json!({"name": "Front", "camera": {"yaw": 0, "pitch": 0}, "results": false})).unwrap();
        app.run("results.render.save", json!({"name": "Clip", "view": "Front", "step": "Impact"})).unwrap();
        app
    }

    /// Every item the tree lists, under each node.
    pub(crate) fn listed(app: &ModelApp) -> Vec<Target> {
        let m = &app.session.model;
        let mut out: Vec<Item> = geometry_items(m);
        out.extend(mesh_items(m));
        for (key, _, kinds) in GROUPS {
            out.extend(group_items(m, key, kinds));
        }
        out.extend(saved_items(app));
        out.into_iter().map(|i| i.target).collect()
    }

    /// Every kind of definition the model keeps has its place in the tree (#A1-08): each is
    /// listed once, so it can be selected, edited and deleted from its row; rigid walls are
    /// items of their own, and saved views and renders are listed under Results.
    #[test]
    fn every_kind_the_model_keeps_is_listed() {
        let app = every_kind();
        let listed = listed(&app);
        for kind in Def::ALL {
            let names = kind.names(&app.session.model);
            let rows: Vec<&String> = listed
                .iter()
                .filter_map(|t| match t {
                    Target::Def(k, n) if *k == kind => Some(n),
                    _ => None,
                })
                .collect();
            assert_eq!(rows, names.iter().collect::<Vec<_>>(), "{kind:?}");
        }
        for kind in [
            Def::Mass,
            Def::Spring,
            Def::Connector,
            Def::SizeControl,
            Def::FaceMerge,
            Def::FaceSplit,
            Def::Stitch,
            Def::Defeature,
            Def::Midsurface,
            Def::Datum,
            Def::InitialField,
            Def::MeshPlan,
            Def::Relaxation,
            Def::Amplitude,
        ] {
            assert!(!kind.names(&app.session.model).is_empty(), "the fixture has a {kind:?}");
        }
        // Amplitudes are listed with the loads and boundary conditions they scale (#1587).
        let loads = group_items(&app.session.model, "loads", &[Def::BoundaryCondition, Def::Load, Def::InitialField, Def::Amplitude]);
        assert!(loads.iter().any(|i| i.target == Target::Def(Def::Amplitude, "Ramp".into())));
        assert!(listed.contains(&Target::RigidWall { step: "Impact".into(), index: 0 }), "{listed:?}");
        assert!(listed.contains(&Target::View("Front".into())) && listed.contains(&Target::Render("Clip".into())));
        // Each kind sits in one place.
        let mut placed: Vec<Def> = GROUPS.iter().flat_map(|(_, _, k)| k.iter().copied()).collect();
        placed.extend([Def::Datum, Def::Partition, Def::FaceMerge, Def::FaceSplit, Def::Stitch, Def::Defeature, Def::Midsurface]);
        placed.extend([Def::SizeControl, Def::MeshPlan, Def::Relaxation]);
        placed.sort_by_key(|k| format!("{k:?}"));
        let mut all = Def::ALL.to_vec();
        all.sort_by_key(|k| format!("{k:?}"));
        assert_eq!(placed, all);
        // An absorb reads as one, with the face it went into.
        let geometry = geometry_items(&app.session.model);
        let sliver = geometry.iter().find(|i| i.label == "Sliver").and_then(|i| i.note.clone());
        assert_eq!(sliver.as_deref(), Some("Base · absorbed into F1:+z"));
    }

    #[test]
    fn mixed_elements_share_one_body_mesh_row_and_untagged_elements_keep_their_kind_row() {
        let mut model = Model::default();
        let points = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.], [0.5, 0.5, 2.]];
        for (i, xyz) in points.into_iter().enumerate() {
            model.set_node(i as u32 + 1, xyz).unwrap();
        }
        model.set_element(1, ElementKind::Hex8, vec![1, 2, 3, 4, 5, 6, 7, 8]).unwrap();
        model.set_element(2, ElementKind::Pyramid5, vec![5, 6, 7, 8, 9]).unwrap();
        model.set_element(3, ElementKind::Rod2, vec![3, 4]).unwrap();
        let region = model.geometry_tag(&fieldcraft_model::GeometryRef::body("Core").unwrap()).unwrap();
        model.tag_element(1, region).unwrap();
        model.tag_element(2, region).unwrap();
        let rows = mesh_rows(&model);
        let [mixed, loose] = rows.as_slice() else { panic!("expected a body mesh and an untagged kind") };
        assert_eq!((mixed.body.as_deref(), mixed.label.as_str(), mixed.count), (Some("Core"), "pyramid5 + hex8 · Core", 2));
        assert_eq!(mixed.kind, None);
        assert_eq!((loose.body.as_deref(), loose.label.as_str(), loose.count), (None, "rod2", 1));
    }

    /// The new kinds read back as their commands' parameters (in the model's SI): a size
    /// control as mesh.size.set takes it, an absorb as geometry.face.absorb, a split as
    /// geometry.face.split.
    #[test]
    fn meshing_helpers_read_back_as_their_parameters() {
        let app = every_kind();
        let m = &app.session.model;
        let size = definition(m, Def::SizeControl, "Fine").unwrap();
        assert_eq!((size["name"].clone(), size["box"]["max"].clone()), (json!("Fine"), json!([0.01, 0.01, 0.01])), "{size}");
        let sliver = definition(m, Def::FaceMerge, "Sliver").unwrap();
        assert_eq!(sliver, json!({"name": "Sliver", "face": {"body": "Base", "face": "F4:side#2"}, "into": "F1:+z"}));
        let fillet = definition(m, Def::FaceMerge, "Fillet").unwrap();
        assert_eq!(fillet["faces"][1], json!({"body": "Base", "face": "F3:blend#1"}));
        let band = definition(m, Def::FaceSplit, "Band").unwrap();
        assert_eq!(band, json!({"name": "Band", "face": {"body": "Base", "face": "F1:+z"}, "datum": "Mid"}));
        assert_eq!(definition(m, Def::Defeature, "Small").unwrap(), json!({"name": "Small", "features": [3, 7]}));
        let thin = definition(m, Def::Midsurface, "Thin").unwrap();
        assert_eq!(thin, json!({"name": "Thin", "body": "Base", "max_thickness": 0.004, "walls": [{"a": "F1:+z", "b": "F1:-z"}]}));
    }

    /// The shapes a frame of the whole window at `size` paints, nested ones flattened.
    fn painted(app: &mut ModelApp, ctx: &egui::Context, size: Vec2) -> Vec<egui::Shape> {
        fn flatten(shape: egui::Shape, out: &mut Vec<egui::Shape>) {
            match shape {
                egui::Shape::Vec(shapes) => shapes.into_iter().for_each(|s| flatten(s, out)),
                other => out.push(other),
            }
        }
        let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, size)), ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();
        let mut shapes = Vec::new();
        out.shapes.into_iter().for_each(|c| flatten(c.shape, &mut shapes));
        shapes
    }

    /// The rows carry no setup status (the Stages dock does): on the defined cantilever, whose
    /// nodes are all set up, the card paints no done disc and no next ring, and a top-level row
    /// starts where its child rows' tree does.
    #[test]
    fn rows_draw_no_status_mark() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 1000.0);
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        settle(&mut app, &ctx, size);
        let card = region(&app, "browser");
        let t = Tokens::get(app.ui.dark);
        let marks: Vec<egui::Shape> = painted(&mut app, &ctx, size)
            .into_iter()
            .filter(|s| match s {
                egui::Shape::Circle(c) => card.contains(c.center) && (c.fill == t.ok || c.stroke.color == t.accent),
                _ => false,
            })
            .collect();
        assert!(marks.is_empty(), "status marks in the browser: {marks:?}");
        let nodes = solidcraft_ui_registry::handles("browser:node:");
        assert!(!nodes.is_empty());
        let inset = nodes.iter().map(|(_, at)| at.x - card.left()).fold(f32::NAN, f32::min);
        let k = solidcraft_theme::Tokens::get();
        assert!(inset < 2.0 * k.space_4 + 1.0, "no column before the rows: {inset} {nodes:?}");
    }

    /// The first frame draws the rows (the card never waits on a measure of itself), and from then
    /// on the card holds every row: its bottom is below the last row's.
    #[test]
    fn the_browser_draws_its_rows_from_the_first_frame() {
        let ctx = egui::Context::default();
        let size = vec2(1240.0, 800.0);
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        draw(&mut app, &ctx, size, Vec::new());
        assert!(!solidcraft_ui_registry::handles("browser:node:").is_empty(), "rows on the first frame");
        settle(&mut app, &ctx, size);
        let card = region(&app, "browser");
        let nodes = solidcraft_ui_registry::handles("browser:node:");
        assert!(nodes.len() >= 3, "{nodes:?}");
        for (name, at) in &nodes {
            assert!(card.contains(*at), "{name} at {at:?} outside the card {card:?}");
        }
        assert!(card.height() > kit::header_height() + 2.0 * kit::row_height(), "more than the header: {card:?}");
    }

    /// A browser first drawn empty (the app starts before its model opens) grows its rows when the
    /// model comes: the header-only card is measured again at the new model.
    #[test]
    fn an_empty_browser_grows_its_rows_when_the_model_opens() {
        let ctx = egui::Context::default();
        let size = vec2(1240.0, 800.0);
        let mut app = ModelApp::new(Session::default());
        settle(&mut app, &ctx, size);
        let empty = region(&app, "browser");
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        settle(&mut app, &ctx, size);
        let full = region(&app, "browser");
        assert!(full.height() > empty.height() + 2.0 * kit::row_height(), "{empty:?} → {full:?}");
        for (name, at) in solidcraft_ui_registry::handles("browser:node:") {
            assert!(full.contains(at), "{name} at {at:?} outside the card {full:?}");
        }
    }

    /// The nodes `ui.inspect` reports as drawn.
    fn shown_nodes(app: &mut ModelApp) -> Vec<String> {
        let v = describe(app);
        v.as_array().into_iter().flatten().filter(|n| n["shown"] == json!(true)).filter_map(|n| n["node"].as_str().map(str::to_string)).collect()
    }

    /// Open the plate design, written to `test`'s own scratch folder (removed once read), so tests
    /// running side by side never remove each other's.
    fn open_plate(app: &mut ModelApp, test: &str) {
        let dir = std::env::temp_dir().join(format!("fieldcraft-browser-plate-{test}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Tet-mesh the open design's first body.
    fn mesh_plate(app: &mut ModelApp) {
        let body = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        app.run("mesh.tet.generate", json!({"body": body, "tolerance": 2.0})).unwrap();
    }

    /// The top-level nodes a drawn frame shows, as it published them in the kit's registry
    /// (`browser:node:<node>`).
    fn drawn_nodes(app: &mut ModelApp) -> Vec<String> {
        let ctx = egui::Context::default();
        settle(app, &ctx, vec2(1400.0, 1400.0));
        solidcraft_ui_registry::handles("browser:node:")
            .into_iter()
            .map(|(handle, _)| handle.trim_start_matches("browser:node:").to_string())
            .collect()
    }

    /// `ui.inspect`'s `browser` reports the tree as the last frame drew it: the nodes drawn.
    fn inspect_matches_frame(app: &mut ModelApp) {
        let drawn = drawn_nodes(app);
        let v = describe(app);
        for n in v.as_array().into_iter().flatten() {
            let node = n["node"].as_str().unwrap_or_default();
            assert_eq!(n["shown"].as_bool(), Some(drawn.iter().any(|d| d == node)), "{node} drawn: {drawn:?} {n}");
        }
    }

    /// Every row's text drawn last frame (the kit's `row:<label>` handles).
    fn row_texts() -> Vec<String> {
        solidcraft_ui_registry::handles("row:").into_iter().map(|(h, _)| h.trim_start_matches("row:").to_string()).collect()
    }

    /// The browser lists only what the model has (owner: "whatever we add, not things we don't
    /// have and are empty"): an empty model shows no node, a design Geometry alone, a mesh brings
    /// Mesh, a material Materials; no row offers to add anything.
    #[test]
    fn nodes_appear_as_the_model_gets_them() {
        let mut app = ModelApp::new(Session::default());
        assert!(shown_nodes(&mut app).is_empty());
        assert!(drawn_nodes(&mut app).is_empty());
        inspect_matches_frame(&mut app);

        open_plate(&mut app, "nodes_appear_as_the_model_gets_them");
        assert_eq!(shown_nodes(&mut app), ["geometry"]);
        inspect_matches_frame(&mut app);

        mesh_plate(&mut app);
        assert_eq!(shown_nodes(&mut app), ["geometry", "mesh"]);
        inspect_matches_frame(&mut app);

        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        assert_eq!(shown_nodes(&mut app), ["geometry", "mesh", "materials"]);
        inspect_matches_frame(&mut app);
        assert!(row_texts().iter().all(|t| !t.starts_with(['+', '＋'])), "{:?}", row_texts());
    }

    /// The tree reads in the setup order the Stages dock and the ribbon show (#1589): its groups
    /// in the dock's order of their stages, and in the ribbon's order of the tabs that make them;
    /// the tree's definitions are drawn in the order it lists for `ui.inspect`.
    #[test]
    fn the_tree_the_dock_and_the_ribbon_agree_on_the_setup_order() {
        use fieldcraft_engine::catalogue::{Tab, Workspace, find};
        use fieldcraft_engine::progress::Stage;
        let drawn: Vec<&str> = GROUPS.iter().map(|(key, ..)| *key).collect();
        let listed: Vec<&str> = NODES.iter().copied().filter(|n| drawn.contains(n)).collect();
        assert_eq!(drawn, listed);
        let at = |node: &str| NODES.iter().position(|n| *n == node).unwrap();
        let stages = [
            ("geometry", Stage::Geometry),
            ("mesh", Stage::Mesh),
            ("materials", Stage::Material),
            ("sets", Stage::Sets),
            ("sections", Stage::Section),
            ("loads", Stage::BoundaryConditions),
            ("steps", Stage::Step),
            ("results", Stage::Results),
        ];
        let stage_at = |s: Stage| Stage::ALL.iter().position(|x| *x == s).unwrap();
        for pair in stages.windows(2) {
            let [(a, sa), (b, sb)] = pair else { continue };
            assert!(at(a) < at(b) && stage_at(*sa) < stage_at(*sb), "{a} before {b}");
        }
        // The Model workspace's tabs, in the order its ribbon draws them, by the group each makes.
        let tab_of = |kind: Def| find(kind.icon()).map(|c| c.tab).unwrap();
        let tabs = [("materials", Def::Material), ("interactions", Def::Coupling), ("loads", Def::Load), ("steps", Def::Step)];
        let tab_at = |t: Tab| Workspace::Model.tabs().iter().position(|x| *x == t).unwrap();
        for pair in tabs.windows(2) {
            let [(a, ka), (b, kb)] = pair else { continue };
            assert!(at(a) < at(b) && tab_at(tab_of(*ka)) < tab_at(tab_of(*kb)), "{a} before {b}");
        }
    }

    /// A fresh sample shows only the nodes it fills: the cantilever has no interactions, fluid
    /// domains or results, and no row offers to add anything.
    #[test]
    fn a_sample_shows_only_its_non_empty_nodes() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        assert_eq!(shown_nodes(&mut app), ["geometry", "mesh", "materials", "sets", "sections", "loads", "steps"]);
        inspect_matches_frame(&mut app);
        let rows = row_texts();
        assert!(!rows.is_empty() && rows.iter().all(|t| !t.starts_with(['+', '＋'])), "{rows:?}");
        app.run("solve.run", json!({})).unwrap();
        assert!(shown_nodes(&mut app).contains(&"results".to_string()));
    }

    /// A solved cantilever whose section was deleted after the solve keeps its results: Results
    /// shows while Sections, now empty, is gone.
    #[test]
    fn results_stay_listed_after_their_section_goes() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run("solve.run", json!({})).unwrap();
        app.run("results.clear", json!({})).unwrap();
        app.run("model.section.delete", json!({"name": "Beam"})).unwrap();
        assert!(app.session.result_steps().next().is_some(), "the solve's results stay");
        let shown = shown_nodes(&mut app);
        assert!(shown.contains(&"results".to_string()) && !shown.contains(&"sections".to_string()), "{shown:?}");
        inspect_matches_frame(&mut app);
    }

    /// The cantilever with its load in a step but no material, section or boundary condition
    /// lists Loads & BCs (it holds the load) and not Materials (empty), and `ui.inspect` says the same.
    #[test]
    fn a_load_alone_lists_loads_without_materials() {
        let skip = ["model.material.create", "model.section.create", "model.boundary_condition.create", "model.step.create"];
        let mut script: Vec<Value> = fieldcraft_engine::sample::cantilever_mesh()
            .as_array()
            .unwrap()
            .iter()
            .filter(|c| !skip.contains(&c["command"].as_str().unwrap_or_default()))
            .cloned()
            .collect();
        script.push(json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "loads": ["Push"]}}));
        let mut app = ModelApp::new(Session::default());
        app.run_script(&Value::Array(script)).unwrap();
        let drawn = drawn_nodes(&mut app);
        assert!(drawn.iter().any(|n| n == "loads") && !drawn.iter().any(|n| n == "materials"), "{drawn:?}");
        inspect_matches_frame(&mut app);
    }

    /// A prescribed displacement and a temperature read apart from a support in the tree (#354,
    /// #355).
    #[test]
    fn driving_and_thermal_conditions_have_their_own_icons() {
        let mut s = Session::default();
        s.run_script(&fieldcraft_engine::sample::rubber_seal()).unwrap();
        assert_eq!(item_icon(&s.model, Def::BoundaryCondition, "Press"), ("model.boundary_condition.create", true));
        assert_eq!(item_icon(&s.model, Def::BoundaryCondition, "Base"), ("model.boundary_condition.create", false));
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "heated-bracket"})).unwrap();
        assert_eq!(item_icon(&s.model, Def::BoundaryCondition, "Heater"), ("model.step.heat", false));
        assert_eq!(item_icon(&s.model, Def::Load, "Air").0, "model.step.heat");
    }

    /// Ties are listed under Interactions, read back and edited like the others (#366).
    /// A step's row carries its procedure's icon: the impact sample's explicit step the Explicit
    /// entry's (#1586).
    #[test]
    fn a_steps_icon_follows_its_procedure() {
        let app = every_kind();
        assert_eq!(item_icon(&app.session.model, Def::Step, "Impact"), ("model.step.explicit", false));
        assert_eq!(item_icon(&app.session.model, Def::Step, "gone"), ("model.step.create", false));
    }

    #[test]
    fn ties_are_interactions() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let sets = Def::Set.names(&app.session.model);
        app.run("interaction.tie", json!({"name": "glue", "main": sets[0], "secondary": sets[1]})).unwrap();
        assert_eq!(Def::Tie.names(&app.session.model), ["glue"]);
        assert_eq!(Def::Tie.edit(&app.session.model, "glue", app.session.units()).map(|(c, _)| c).as_deref(), Some("interaction.tie.edit"));
        assert!(crate::describe::rows(&app.session.model, Def::Tie, "glue", app.session.units()).is_some_and(|r| !r.is_empty()));
    }

    /// A set a remesh marked stale says so in its row until it is defined again (#1599).
    #[test]
    fn a_stale_set_is_noted_in_its_row() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run("model.set.create", json!({"name": "Picked", "nodes": [1, 2]})).unwrap();
        let note = |app: &ModelApp| {
            let items = group_items(&app.session.model, "sets", &[Def::Set]);
            items.into_iter().find(|i| i.label == "Picked").unwrap().note
        };
        assert_eq!(note(&app), None);
        app.session.model.mark_sets_stale(&["Picked".to_string()], "a remesh replaced the mesh they were on");
        assert_eq!(note(&app).as_deref(), Some("stale"));
        app.run("model.set.edit", json!({"name": "Picked", "nodes": [1, 2]})).unwrap();
        assert_eq!(note(&app), None);
    }

    /// A set a remesh marked stale opens for editing without the mark, which its command does not
    /// take, and OK clears it (#1599).
    #[test]
    fn a_stale_set_is_edited_without_its_mark() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run("model.set.create", json!({"name": "Picked", "nodes": [1, 2]})).unwrap();
        app.session.model.mark_sets_stale(&["Picked".to_string()], "a remesh replaced the mesh they were on");
        let (command, params) = Def::Set.edit(&app.session.model, "Picked", app.session.units()).unwrap();
        assert_eq!((command.as_str(), &params), ("model.set.edit", &json!({"name": "Picked", "nodes": [1, 2]})));
        app.run(&command, params).unwrap();
        assert!(app.session.model.set("Picked").is_some_and(|s| s.stale.is_none()));
    }

    #[test]
    fn definitions_read_back_as_their_parameters() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let m = &app.session.model;
        assert_eq!(Def::Step.names(m), ["Load", "Modes"]);
        let steel = definition(m, Def::Material, "Steel").unwrap();
        assert_eq!(steel["name"], "Steel");
        assert!(steel.get("elastic").is_some(), "{steel}");
        assert!(definition(m, Def::Load, "nope").is_none());
        for kind in Def::ALL {
            let no_edit = [Def::Partition, Def::FaceMerge, Def::FaceSplit, Def::Stitch, Def::InitialField, Def::MeshPlan, Def::Relaxation];
            let verbs: &[&str] = if no_edit.contains(&kind) { &["create", "delete"] } else { &["create", "edit", "delete"] };
            for verb in verbs {
                assert!(fieldcraft_engine::find_command(&kind.command(verb)).is_some(), "{kind:?} {verb}");
            }
            assert!(fieldcraft_engine::catalogue::find(kind.icon()).is_some());
        }
    }

    /// Draw a frame of the whole window at `size`, with `events` in it.
    fn draw(app: &mut ModelApp, ctx: &egui::Context, size: Vec2, events: Vec<egui::Event>) {
        let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, size)), events, ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();
    }

    fn settle(app: &mut ModelApp, ctx: &egui::Context, size: Vec2) {
        for _ in 0..3 {
            draw(app, ctx, size, Vec::new());
        }
    }

    fn region(app: &ModelApp, name: &str) -> Rect {
        app.layout.get(name).copied().unwrap_or_else(|| panic!("no {name} in {:?}", app.layout.keys()))
    }

    fn press(at: Pos2, pressed: bool) -> egui::Event {
        egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::default() }
    }

    fn click(app: &mut ModelApp, ctx: &egui::Context, size: Vec2, at: Pos2) {
        draw(app, ctx, size, vec![egui::Event::PointerMoved(at)]);
        draw(app, ctx, size, vec![press(at, true)]);
        draw(app, ctx, size, vec![press(at, false)]);
        settle(app, ctx, size);
    }

    fn key(key: egui::Key) -> egui::Event {
        egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::NONE }
    }

    #[test]
    fn arrows_move_browser_focus_without_activating_rows() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        settle(&mut app, &ctx, size);
        let geometry = egui::Id::unique("fc_row_geometry");
        let mesh = egui::Id::unique("fc_row_mesh");
        let focused = || ctx.memory(|m| m.focused());
        let at = solidcraft_ui_registry::handle_at("row:Geometry").unwrap();
        click(&mut app, &ctx, size, at);
        assert_eq!(focused(), Some(geometry));
        assert!(has_keyboard_focus(&ctx, geometry));
        // The click folded Geometry open; closed, Mesh is the next row.
        app.tree_open.remove("geometry");
        settle(&mut app, &ctx, size);

        let tree_open = app.tree_open.clone();
        let press = |app: &mut ModelApp, key_code| draw(app, &ctx, size, vec![key(key_code)]);
        press(&mut app, egui::Key::ArrowUp);
        assert_eq!(focused(), Some(geometry));
        press(&mut app, egui::Key::ArrowDown);
        assert_eq!(focused(), Some(mesh));
        press(&mut app, egui::Key::ArrowUp);
        assert_eq!(focused(), Some(geometry));
        assert_eq!(app.tree_open, tree_open);
        assert!(app.dialog.is_none());

        // Clicking a row gives it keyboard focus and the workspace shortcuts still work.
        let raw = egui::RawInput { events: vec![key(egui::Key::S)], ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.shortcuts(ui.ctx()));
        out.textures_delta.clear();
        assert!(app.ui.palette);
    }

    /// Click the row called `name` with `modifiers` held.
    fn click_row(app: &mut ModelApp, ctx: &egui::Context, name: &str, modifiers: egui::Modifiers) {
        let size = vec2(1400.0, 900.0);
        let at = solidcraft_ui_registry::handle_at(&format!("row:{name}")).unwrap_or_else(|| panic!("no row {name}"));
        let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers };
        let held = egui::Event::ModifiersChanged;
        draw(app, ctx, size, vec![held(modifiers), egui::Event::PointerMoved(at)]);
        draw(app, ctx, size, vec![button(true)]);
        draw(app, ctx, size, vec![button(false)]);
        draw(app, ctx, size, vec![held(egui::Modifiers::NONE)]);
        settle(app, ctx, size);
    }

    /// Ctrl+click and Shift+click select several rows, and Delete asks once and deletes them all
    /// (#1928); a plain click goes back to one.
    #[test]
    fn several_rows_are_selected_and_deleted_together() {
        let mut app = ModelApp::new(Session::default());
        for name in ["Ash", "Beech", "Cedar", "Douglas", "Elm"] {
            app.run("model.material.create", json!({"name": name, "elastic": {"type": "isotropic", "young": 10000, "poisson": 0.3}})).unwrap();
        }
        app.select_definition(None);
        app.tree_open.insert("materials".into());
        let ctx = egui::Context::default();
        settle(&mut app, &ctx, vec2(1400.0, 900.0));
        let names = |app: &ModelApp| app.selected_definitions().into_iter().map(|(_, n)| n).collect::<Vec<_>>();
        let (none, ctrl, shift) = (egui::Modifiers::NONE, egui::Modifiers::COMMAND, egui::Modifiers::SHIFT);
        click_row(&mut app, &ctx, "Beech", none);
        assert_eq!(names(&app), ["Beech"]);
        click_row(&mut app, &ctx, "Douglas", ctrl);
        assert_eq!(names(&app), ["Douglas", "Beech"], "the last one's properties show");
        click_row(&mut app, &ctx, "Douglas", ctrl);
        assert_eq!(names(&app), ["Beech"]);
        click_row(&mut app, &ctx, "Elm", shift);
        assert_eq!(names(&app), ["Beech", "Cedar", "Douglas", "Elm"]);
        click_row(&mut app, &ctx, "Ash", shift);
        assert_eq!(names(&app), ["Beech", "Ash"], "from the same row again");
        click_row(&mut app, &ctx, "Beech", none);
        assert_eq!(names(&app), ["Beech"], "a plain click keeps its own row alone");
        click_row(&mut app, &ctx, "Cedar", shift);
        let raw = egui::RawInput { events: vec![key(egui::Key::Delete)], ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.shortcuts(ui.ctx()));
        out.textures_delta.clear();
        let Some(crate::files::Prompt::DeleteMany(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert_eq!(ask.question(), "Delete 2 items: material `Beech`, material `Cedar`?");
        settle(&mut app, &ctx, vec2(1400.0, 900.0));
        app.answer_delete_many(true);
        assert_eq!(Def::Material.names(&app.session.model), ["Ash", "Douglas", "Elm"]);
        assert!(app.selected_definitions().is_empty() && app.prompt.is_none());
    }

    /// The browser has no model-name row: the document tab carries the name.
    #[test]
    fn no_row_names_the_model() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let ctx = egui::Context::default();
        settle(&mut app, &ctx, vec2(1400.0, 900.0));
        assert!(solidcraft_ui_registry::handle_at(&format!("row:{}", app.model_name())).is_none());
        assert!(solidcraft_ui_registry::handle_at("row:Geometry").is_some());
    }

    /// F2 on a focused instance row opens its rename form, as its menu's Rename (F2) says.
    #[test]
    fn f2_on_an_instance_row_renames_it() {
        let place = |id: &str, name: &str, component: &str, parent: Option<&str>, body: &str| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: name.into(),
            path: String::new(),
            component: component.into(),
            parent: parent.map(str::to_string),
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            bodies: if body.is_empty() { Vec::new() } else { vec![body.to_string()] },
            visible: true,
            suppressed: false,
        };
        let mut app = ModelApp::new(Session::default());
        let jaws = vec![
            place("1", "Clamp:1", "Clamp", None, ""),
            place("1/2", "Jaw:1", "Jaw", Some("1"), "J1"),
            place("1/3", "Jaw:2", "Jaw", Some("1"), "J2"),
        ];
        app.session.model.set_instances(jaws).unwrap();
        app.tree_open.insert("geometry".into());
        app.tree_open.insert("part:1/Jaw".into());
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        settle(&mut app, &ctx, size);
        assert!(solidcraft_ui_registry::handle_at("row:Jaw:2").is_some());
        ctx.memory_mut(|m| m.request_focus(egui::Id::unique(("fc_row_part", "inst:1/3"))));
        draw(&mut app, &ctx, size, vec![key(egui::Key::F2)]);
        settle(&mut app, &ctx, size);
        let form = app.dialog.as_ref().map(|d| (d.command, serde_json::from_str::<Value>(&d.text).unwrap_or_default()));
        assert_eq!(form.as_ref().map(|(c, p)| (*c, p["instance"].clone())), Some(("assembly.instance.rename", json!("1/3"))), "{form:?}");
    }

    /// Two parts, one of two meshed bodies: under Mesh, the part's row has each body's mesh below
    /// it, with the menu that deletes it.
    #[test]
    fn a_multi_body_parts_mesh_lists_its_bodies() {
        let mut model = Model::default();
        let place = |id: &str, component: &str, bodies: &[&str]| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: format!("{component}:1"),
            path: String::new(),
            component: component.into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            bodies: bodies.iter().map(|b| b.to_string()).collect(),
            visible: true,
            suppressed: false,
        };
        for (k, body) in ["J1", "J2", "K"].into_iter().enumerate() {
            let x = 2.0 * k as f64;
            let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
            let first = 8 * k as u32 + 1;
            for (i, c) in corners.into_iter().enumerate() {
                model.set_node(first + i as u32, [c[0] + x, c[1], c[2]]).unwrap();
            }
            let label = k as u32 + 1;
            model.set_element(label, ElementKind::Hex8, (first..first + 8).collect()).unwrap();
            let region = model.geometry_tag(&fieldcraft_model::GeometryRef::body(body).unwrap()).unwrap();
            model.tag_element(label, region).unwrap();
        }
        model.set_instances(vec![place("1", "Jaw", &["J1", "J2"]), place("2", "Base", &["K"])]).unwrap();
        let mut session = Session::default();
        session.model = model;
        let mut app = ModelApp::new(session);
        app.tree_open.insert("mesh".into());
        let ctx = egui::Context::default();
        settle(&mut app, &ctx, vec2(1400.0, 900.0));
        let texts = row_texts();
        for body in ["hex8 · J1", "hex8 · J2"] {
            assert!(texts.iter().any(|t| t == body), "{body}: {texts:?}");
        }
    }

    /// The cantilever sample (a bar part, meshed) is one meshed part named after the sample.
    #[test]
    fn the_cantilever_sample_is_one_meshed_part() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let parts = parts_of(&app);
        assert_eq!(parts.parts, 1);
        let first = parts.nodes.first().map(|n| (n.label.as_str(), n.note.as_str()));
        assert_eq!(first, Some(("Cantilever", "part · meshed")));
        app.tree_open.insert("geometry".into());
        settle(&mut app, &ctx, size);
        assert!(solidcraft_ui_registry::handle_at("row:Cantilever").is_some());
    }

    /// Clicking the part row selects the part's bodies in the view, and the row shows selected.
    #[test]
    fn clicking_a_part_row_selects_its_bodies() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = ModelApp::new(Session::default());
        open_plate(&mut app, "part-row");
        app.tree_open.insert("geometry".into());
        settle(&mut app, &ctx, size);
        let design = app.session.design.clone().unwrap();
        let at = solidcraft_ui_registry::handle_at(&format!("row:{}", design.name)).unwrap();
        click(&mut app, &ctx, size, at);
        let picked: Vec<crate::selection::Item> = app.pick.selection.items().iter().cloned().collect();
        let bodies: Vec<crate::selection::Item> = design
            .bodies
            .iter()
            .map(|b| crate::selection::Item::Geometry(fieldcraft_model::GeometryRef { body: b.name.clone(), entity: fieldcraft_model::Entity::Body }))
            .collect();
        assert!(!bodies.is_empty());
        assert_eq!(picked, bodies);
        let parts = parts_of(&app);
        assert!(parts.nodes.first().is_some_and(|n| parts::covers(n, &selected_bodies(&app))));
    }

    #[test]
    fn boundary_arrows_reveal_clipped_focused_rows() {
        let rows = [egui::Id::unique("first"), egui::Id::unique("last")];
        for (index, arrow, shown_offset, hidden_offset) in [(0, egui::Key::ArrowUp, 0.0, 220.0), (1, egui::Key::ArrowDown, 220.0, 0.0)] {
            let mut app = ModelApp::new(Session::default());
            let ctx = egui::Context::default();
            let mut frame = |offset, events| {
                let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(320.0, 140.0))), events, ..Default::default() };
                let mut visible = [false; 2];
                let mut out = ctx.run_ui(raw, |ui| {
                    let mut area = egui::ScrollArea::vertical().max_height(90.0);
                    if let Some(offset) = offset {
                        area = area.vertical_scroll_offset(offset);
                    }
                    visible = area
                        .show(ui, |ui| {
                            let mut tree = Tree::default();
                            let first = draw_row(&mut app, ui, rows[0], &Row { label: "First", ..Default::default() }, &mut tree);
                            ui.add_space(240.0);
                            let last = draw_row(&mut app, ui, rows[1], &Row { label: "Last", ..Default::default() }, &mut tree);
                            tree.navigate(ui, Color32::BLUE);
                            [first.response.is_some(), last.response.is_some()]
                        })
                        .inner;
                });
                out.textures_delta.clear();
                visible
            };

            frame(Some(shown_offset), vec![]);
            let row = rows[index];
            ctx.memory_mut(|m| m.request_focus(row));
            assert!(frame(None, vec![])[index]);
            assert!(!frame(Some(hidden_offset), vec![])[index]);
            assert!(!frame(None, vec![])[index]);
            assert_eq!(ctx.memory(|m| m.focused()), Some(row));

            frame(None, vec![key(arrow)]);
            // egui applies the scroll target after laying out the first repaint.
            frame(None, vec![]);
            assert!(frame(None, vec![])[index]);
            assert_eq!(ctx.memory(|m| m.focused()), Some(row));
        }
    }

    #[test]
    fn arrow_navigation_scrolls_and_skips_collapsed_children() {
        let mut app = ModelApp::new(Session::default());
        open_plate(&mut app, "arrow_navigation");
        mesh_plate(&mut app);
        for i in 0..24 {
            app.run("geometry.datum", json!({"name": format!("Plane_{i:02}"), "by": {"type": "offset", "plane": "yz", "offset": i}})).unwrap();
        }
        app.tree_open.insert("geometry".into());
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 440.0);
        settle(&mut app, &ctx, size);
        assert!(solidcraft_ui_registry::handle_at("row:Plane_23").is_none());
        let row = egui::Id::unique(("fc_row_item", Target::Def(Def::Datum, "Plane_00".into())));
        ctx.memory_mut(|m| m.request_focus(row));
        for _ in 0..23 {
            draw(&mut app, &ctx, size, vec![key(egui::Key::ArrowDown)]);
        }
        settle(&mut app, &ctx, size);
        let last = egui::Id::unique(("fc_row_item", Target::Def(Def::Datum, "Plane_23".into())));
        assert_eq!(ctx.memory(|m| m.focused()), Some(last));
        assert!(solidcraft_ui_registry::handle_at("row:Plane_23").is_some());
        assert!(app.selected.is_none());

        app.tree_open.remove("geometry");
        settle(&mut app, &ctx, size);
        let geometry = egui::Id::unique("fc_row_geometry");
        ctx.memory_mut(|m| m.request_focus(geometry));
        draw(&mut app, &ctx, size, vec![key(egui::Key::ArrowDown)]);
        assert_eq!(ctx.memory(|m| m.focused()), Some(egui::Id::unique("fc_row_mesh")));
    }

    #[test]
    fn imported_series_has_one_browser_row_and_reopens_its_saved_frame() {
        let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip/bending.pvd");
        let project = std::env::temp_dir().join(format!("fieldcraft-browser-series-{}.fieldcraft", std::process::id()));
        let mut app = ModelApp::new(Session::default());
        app.run("results.import.vtu", json!({"path":source})).unwrap();
        app.run("results.external.view", json!({"frame":1,"show":false})).unwrap();
        app.run("file.save_as", json!({"path":project})).unwrap();
        let mut reopened = ModelApp::new(Session::default());
        reopened.run("file.open", json!({"path":project})).unwrap();
        let _ = std::fs::remove_file(project);
        assert_eq!(shown_nodes(&mut reopened), ["results"]);
        assert!(reopened.session.model.steps().is_empty());
        let size = vec2(1400., 1000.);
        let ctx = egui::Context::default();
        settle(&mut reopened, &ctx, size);
        let row = region(&reopened, "browser/external_results");
        click(&mut reopened, &ctx, size, row.center());
        let (_, view) = fieldcraft_engine::external_view::visible(&reopened.session).unwrap();
        assert_eq!(view.frame, 1);
        assert_eq!(reopened.ui.tab, fieldcraft_engine::catalogue::Tab::Export);
        assert!(reopened.dialog.is_none());
    }

    /// The browser is a card at the top left of the viewport, a gap from the ribbon and the
    /// window's edge, 220 pt wide by default and as tall as its rows: it grows as nodes appear,
    /// and the overlays and forms stand beside it. Rows beyond the column scroll, the card stopping
    /// a gap above History. With History docked at the top, the card starts a gap below it.
    #[test]
    fn the_card_is_as_tall_as_its_rows() {
        let gap = kit::SHELL_GAP;
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 1400.0);
        let card_at = |app: &mut ModelApp| {
            settle(app, &ctx, size);
            region(app, "browser")
        };
        let mut app = ModelApp::new(Session::default());
        let empty = card_at(&mut app);
        let (ribbon, view) = (region(&app, "ribbon"), region(&app, "viewport"));
        assert!((empty.left() - gap).abs() < 0.5 && (empty.top() - (ribbon.bottom() + gap)).abs() < 1.0, "{empty:?} {ribbon:?}");
        assert!((empty.width() - 220.0).abs() < 0.5, "the default width: {empty:?}");
        let floor = app.shell.bottom_dock_top.unwrap_or(view.bottom());
        assert!(empty.bottom() < floor - gap - 1.0, "an empty model's card is its header: {empty:?} {floor}");
        assert!(view.left() <= 0.5 && view.contains_rect(empty), "{view:?} {empty:?}");
        assert_eq!(app.shell.left_dock_right, Some(empty.right()), "forms and overlays stand beside the card");
        // Each node that appears adds its row.
        open_plate(&mut app, "the_card_is_as_tall_as_its_rows");
        let design = card_at(&mut app);
        mesh_plate(&mut app);
        let meshed = card_at(&mut app);
        assert!(empty.height() < design.height() && design.height() < meshed.height(), "{empty:?} {design:?} {meshed:?}");
        assert_eq!((design.top(), design.width()), (empty.top(), empty.width()));
        // History docked at the top: the card starts below it.
        app.set_history_dock(crate::shell::HistoryDock::Top);
        let top = card_at(&mut app);
        let history = region(&app, "timeline");
        assert!((top.top() - (history.bottom() + gap)).abs() < 1.0, "{top:?} {history:?}");
        assert!((top.height() - meshed.height()).abs() < 0.5, "the same rows: {top:?} {meshed:?}");
        // More rows than fit a short window: the card stops a gap above History.
        let size = vec2(1400.0, 560.0);
        let mut app = every_kind();
        app.tree_open.extend(["geometry", "mesh", "results"].map(String::from));
        app.tree_open.extend(GROUPS.iter().map(|(key, _, _)| key.to_string()));
        settle(&mut app, &ctx, size);
        let card = region(&app, "browser");
        let floor = app.shell.bottom_dock_top.unwrap_or(region(&app, "viewport").bottom());
        assert!(card.bottom() < floor && floor - card.bottom() < gap + 1.0, "{card:?} {floor}");
    }

    /// The gaps around the shell's cards are the view's, as SolidCraft's (it shields only the
    /// cards from the view's input): a drag that starts between the workspace and ribbon cards,
    /// above them or left of the browser card orbits; one that starts on a card does not.
    #[test]
    fn the_gaps_around_the_cards_belong_to_the_view() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        // A left drag turns the view in Orbit (the bar starts in Select, where it draws a box).
        app.nav = crate::BarMode::Orbit;
        settle(&mut app, &ctx, size);
        let (ws, ribbon, card) = (region(&app, "workspace_switcher"), region(&app, "ribbon:card"), region(&app, "browser"));
        let drag = |app: &mut ModelApp, from: Pos2| {
            let before = format!("{:?}", app.cam);
            draw(app, &ctx, size, vec![egui::Event::PointerMoved(from)]);
            draw(app, &ctx, size, vec![press(from, true)]);
            for step in 1..=6 {
                draw(app, &ctx, size, vec![egui::Event::PointerMoved(from + vec2(15.0 * step as f32, 8.0 * step as f32))]);
            }
            draw(app, &ctx, size, vec![press(from + vec2(90.0, 48.0), false)]);
            settle(app, &ctx, size);
            format!("{:?}", app.cam) != before
        };
        for gap in [
            pos2((ws.right() + ribbon.left()) / 2.0, ribbon.center().y),
            pos2(ribbon.center().x, (region(&app, "ribbon").top() + ribbon.top()) / 2.0),
            pos2(card.left() / 2.0, card.center().y),
        ] {
            assert!(drag(&mut app, gap), "a drag from the gap at {gap:?} turns the view");
        }
        assert!(!drag(&mut app, card.center()), "a drag on the browser card leaves the view");
    }

    /// A sample opened in the window is framed in the view the cards leave free.
    #[test]
    fn an_opened_sample_is_framed_beside_the_cards() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = ModelApp::new(Session::default());
        settle(&mut app, &ctx, size);
        app.open_sample("cantilever");
        app.wait_loaded();
        for _ in 0..8 {
            draw(&mut app, &ctx, size, Vec::new());
        }
        assert!(app.framed(), "{:?} {:?}", app.cam, app.viewport.overlays);
    }

    /// The header's chevron folds the card to its header, and unfolds it.
    #[test]
    fn folding_leaves_only_the_header() {
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = every_kind();
        settle(&mut app, &ctx, size);
        let open = region(&app, "browser");
        let collapse = region(&app, "browser:collapse");
        assert!(open.height() > 120.0, "{open:?}");
        click(&mut app, &ctx, size, collapse.center());
        assert!(app.ui.browser_collapsed);
        let folded = region(&app, "browser");
        assert_eq!((folded.min, folded.width()), (open.min, open.width()));
        assert!(folded.height() < 60.0, "{folded:?}");
        let collapse = region(&app, "browser:collapse");
        click(&mut app, &ctx, size, collapse.center());
        assert!(!app.ui.browser_collapsed);
        assert_eq!(region(&app, "browser"), open);
    }

    /// Dragging the card's right edge changes its width, which the preferences keep for the
    /// next run; a width out of range is held to it.
    #[test]
    fn the_width_persists() {
        use std::{cell::RefCell, rc::Rc};
        type Kept = Rc<RefCell<Option<Vec<u8>>>>;
        let services = |kept: &Kept| {
            let (load, save) = (kept.clone(), kept.clone());
            let store = crate::files::PrefsStore {
                load: Box::new(move || load.borrow().clone()),
                save: Box::new(move |b| {
                    *save.borrow_mut() = Some(b.to_vec());
                    Ok(())
                }),
            };
            crate::files::Services { prefs: Some(store), ..Default::default() }
        };
        let kept = Kept::default();
        let ctx = egui::Context::default();
        let size = vec2(1400.0, 900.0);
        let mut app = ModelApp::new(Session::default()).with_services(services(&kept));
        settle(&mut app, &ctx, size);
        let rail = region(&app, "browser:rail").center();
        draw(&mut app, &ctx, size, vec![egui::Event::PointerMoved(rail)]);
        draw(&mut app, &ctx, size, vec![press(rail, true)]);
        for step in 1..=6 {
            draw(&mut app, &ctx, size, vec![egui::Event::PointerMoved(rail + vec2(10.0 * step as f32, 0.0))]);
        }
        draw(&mut app, &ctx, size, vec![press(rail + vec2(60.0, 0.0), false)]);
        settle(&mut app, &ctx, size);
        let width = app.ui.browser_width;
        assert!((width - (WIDTH + 60.0)).abs() <= 1.0, "{width}");
        assert!((region(&app, "browser").width() - width).abs() < 0.5);
        // The next run opens with it.
        let ctx = egui::Context::default();
        let mut next = ModelApp::new(Session::default()).with_services(services(&kept));
        assert_eq!(next.ui.browser_width, width);
        settle(&mut next, &ctx, size);
        assert!((region(&next, "browser").width() - width).abs() < 0.5);
        // Widths out of range are held to it.
        assert_eq!(super::width(f32::NAN), WIDTH);
        assert_eq!(super::width(1e9), MAX_WIDTH);
        assert_eq!(super::width(-5.0), MIN_WIDTH);
    }

    /// The translucent browser changes the card's fill and nothing else: the same place and size,
    /// the view beside it untouched.
    #[test]
    fn float_changes_only_the_fill() {
        let ctx = egui::Context::default();
        let size = vec2(1000.0, 700.0);
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        settle(&mut app, &ctx, size);
        let (card, header) = (region(&app, "browser"), region(&app, "browser:header"));
        let capture = crate::capture::CaptureSize { width: size.x, height: size.y, scale: 1.0 };
        let pixel = |image: &egui::ColorImage, p: Pos2| image.pixels()[p.y as usize * image.resolution()[0] + p.x as usize];
        // An unobstructed background pixel in the header, and the view beside the card.
        let (inside, beside) = (pos2(header.center().x, header.top() + 3.0), pos2(card.right() + 40.0, header.center().y));
        let opaque = app.capture(capture).unwrap();
        app.ui.browser_float = true;
        settle(&mut app, &ctx, size);
        assert_eq!(region(&app, "browser"), card);
        let float = app.capture(capture).unwrap();
        assert_eq!(pixel(&opaque, inside), Tokens::get(app.ui.dark).toolbar);
        assert_ne!(pixel(&float, inside), pixel(&opaque, inside), "the view shows through");
        assert_eq!(pixel(&float, beside), pixel(&opaque, beside));
    }
}
