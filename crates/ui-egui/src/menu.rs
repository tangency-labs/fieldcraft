//! The item menu: what a right click on a browser row offers, and on a datum, partition or
//! picked entity in the viewport. Edit… opens the item's edit form, Duplicate… opens the create
//! form filled in from the item, Hide/Show and Isolate change the view (`view.*`), Active in step
//! switches a boundary condition or load on or off per step (`model.step.activate`), Rename…
//! opens `model.rename` (every reference follows the new name), Apply… applies a mesh plan or
//! relaxation field (its apply form, filled in), Restore shows a saved view (`view.restore`),
//! and Delete… asks first (a seed's, a rigid wall's and a mesh entity's Delete runs at once: undo
//! brings it back) ([`crate::files::Prompt::Delete`]): it lists what uses the item, and refuses,
//! or for a datum deletes its partitions with it. The entries on picked entities open the
//! command's form with the entity as the selection ([`ModelApp::use_selection_in_dialog`]).
//! Every entry runs the same command as the ribbon, the forms and scripts.

use fieldcraft_engine::{ItemKind, ViewItem};
use fieldcraft_model::{Entity, GeometryRef};
use serde::Serialize;
use serde_json::{Value, json};

use crate::ModelApp;
use crate::browser::Def;
use crate::selection::{Filter, Item, Mode, Selection};
use solidcraft_ui_kit as kit;

/// What the menu is for.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Target {
    /// A body of the open design.
    Body(String),
    /// The generated elements classified on one body.
    Mesh(String),
    /// An imported surface.
    Surface(String),
    /// A model definition, datum or partition.
    Def(Def, String),
    /// The seed on a design edge or face.
    Seed(GeometryRef),
    /// The model's global element size (`mesh.size.global`).
    GlobalSize,
    /// A saved view (`view.save`).
    View(String),
    /// A saved render (`results.render.save`).
    Render(String),
    /// A rigid wall of an explicit dynamics step: the step, and the wall's index in its walls.
    RigidWall { step: String, index: usize },
    /// A face, edge or vertex of a design body.
    SubGeometry(GeometryRef),
    /// A node, element or element face of the mesh.
    /// `free`: for a node, that no element uses it (the only node `mesh.node.remove` takes).
    MeshEntity(Item, bool),
    /// The selection, when the click is on one of its several items: the items stay in
    /// `ModelApp::pick`; the target holds what the menu needs of them.
    MultiSelection {
        /// The bodies the selected geometry belongs to, each once.
        bodies: Vec<String>,
        /// The one filter that picks every selected item (`None` for a mix).
        filter: Option<Filter>,
    },
    /// The viewport where nothing is picked.
    ViewportBackground,
    /// A part, part instance or assembly row of Geometry: its label, its bodies, the component it
    /// places (none for a design without instances), and the instance it is (instance rows only:
    /// a part row acts on its component).
    Part { label: String, bodies: Vec<String>, component: Option<String>, instance: Option<String> },
}

impl Target {
    /// The target of a click on `item` of `model`.
    pub fn from_item(item: &Item, model: &fieldcraft_model::Model) -> Target {
        match item {
            Item::Geometry(g) if g.entity == Entity::Body => Target::Body(g.body.clone()),
            Item::Geometry(g) => Target::SubGeometry(g.clone()),
            // One pass over the elements, once per menu opening.
            Item::Node(n) => Target::MeshEntity(item.clone(), !model.elements().values().any(|e| e.nodes.contains(n))),
            Item::Element(_) | Item::Face(_) | Item::Edge(_) => Target::MeshEntity(item.clone(), true),
        }
    }

    /// The target of a right click on `item` with `selection` selected: the selection when the
    /// click is on one of several selected items (one pass over it, once per menu opening),
    /// else the item alone.
    pub fn of_click(item: &Item, selection: &Selection, model: &fieldcraft_model::Model) -> Target {
        if selection.len() > 1 && selection.items().contains(item) {
            Target::MultiSelection { bodies: crate::selection::bodies(selection).unwrap_or_default(), filter: selection.filter() }
        } else {
            Target::from_item(item, model)
        }
    }

    /// The viewport item it is, when the viewport hides and shows it on its own.
    pub fn item(&self) -> Option<ViewItem> {
        let (kind, name) = match self {
            Target::Body(n) => (ItemKind::Body, n),
            Target::Surface(n) => (ItemKind::Surface, n),
            Target::Def(def, n) => (def.item_kind()?, n),
            Target::Mesh(_)
            | Target::Seed(_)
            | Target::GlobalSize
            | Target::View(_)
            | Target::Render(_)
            | Target::RigidWall { .. }
            | Target::SubGeometry(_)
            | Target::MeshEntity(..)
            | Target::MultiSelection { .. }
            | Target::ViewportBackground
            | Target::Part { .. } => return None,
        };
        Some(ViewItem { kind, name: name.clone() })
    }

    /// The item a single picked entity stands for, which the entries that use the selection pick
    /// first.
    fn picked(&self) -> Option<Item> {
        match self {
            Target::Body(b) => Some(Item::Geometry(GeometryRef { body: b.clone(), entity: Entity::Body })),
            Target::SubGeometry(g) => Some(Item::Geometry(g.clone())),
            Target::MeshEntity(i, _) => Some(i.clone()),
            _ => None,
        }
    }
}

/// The viewport item `target` shows and hides with: its own ([`Target::item`]), or for the mesh
/// of a design body that body, whose elements are drawn and hidden with it.
pub(crate) fn view_item(app: &ModelApp, target: &Target) -> Option<ViewItem> {
    match target {
        Target::Mesh(body) if app.session.design.as_ref().is_some_and(|d| d.body(body).is_some()) => {
            Some(ViewItem { kind: ItemKind::Body, name: body.clone() })
        }
        _ => target.item(),
    }
}

/// The viewport items Hide, Show and Isolate act on: a part's bodies, else [`view_item`].
fn view_items(app: &ModelApp, target: &Target) -> Vec<ViewItem> {
    match target {
        Target::Part { bodies, .. } => bodies.iter().map(|b| ViewItem { kind: ItemKind::Body, name: b.clone() }).collect(),
        _ => view_item(app, target).into_iter().collect(),
    }
}

/// A menu entry chosen.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Action {
    Edit,
    /// Rename a definition (`model.rename`'s form, filled in).
    Rename,
    /// The create form of a definition, filled in from it under a new name.
    Duplicate,
    /// Suppress a datum or partition, or bring it back.
    Suppress(bool),
    Hide,
    Show,
    Isolate,
    /// Draw a meshed body as its element edges only (`true`), or shaded again.
    Wireframe(bool),
    ShowAll,
    FitView,
    /// Switch a boundary condition or load on or off in a step.
    Active {
        step: String,
        active: bool,
    },
    /// Show a saved view.
    Restore,
    /// Apply a mesh plan or a relaxation field to the mesh (its apply form, filled in).
    Apply,
    Delete,
    /// Check a body's geometry (`geometry.check`).
    CheckGeometry,
    /// Check a fluid region's finite-volume case (`model.fluid_region.check`); its reply shows in the context panel.
    CheckRegion,
    /// Solve the finite-volume step that names a fluid region (`solve.fluid`).
    SolveRegion,
    /// Verify the elements of a set (`mesh.verify`).
    VerifySet,
    /// Open a stale set's form without its labels, for geometry to be picked (`model.set.edit`).
    RebuildSet,
    /// The quality of the mesh, or of the picked elements (`mesh.quality`).
    InspectQuality,
    /// A set of the picked entities (`model.set.create`).
    CreateSet,
    /// A section on the picked entities (`model.section.create`).
    AssignMaterial,
    /// Seed the picked face or edge (`mesh.seed.face`, `mesh.seed.edge`).
    SeedGeometry,
    /// Move the picked nodes (`mesh.node.move`).
    Transform,
    /// A datum point at the picked entity (`geometry.datum.point`).
    CreateDatumPoint,
    /// Write the mesh's surface as STL (`mesh.export.stl`).
    ExportStl,
    /// Mesh a part (`mesh.tet.generate`'s form on its body or bodies).
    MeshPart,
    /// Frame a part's bodies in the viewport.
    FitPart,
    /// Select the bodies of every instance of a part's component.
    SelectInstances,
    /// Select the mesh on a body or a face (`mesh.on_geometry`), of the filter's mesh kind.
    SelectMesh,
}

/// Whether `target` is active in each step (boundary conditions and loads; empty for the rest).
fn activity(app: &ModelApp, target: &Target) -> Vec<(String, bool)> {
    let steps = app.session.model.steps();
    match target {
        Target::Def(Def::BoundaryCondition, n) => steps.iter().map(|s| (s.name.clone(), s.boundary_conditions.contains(n))).collect(),
        Target::Def(Def::Load, n) => steps.iter().map(|s| (s.name.clone(), s.loads.contains(n))).collect(),
        _ => Vec::new(),
    }
}

/// The hover text of `action` on `target`, in words: what the entry does, never a command id.
/// `None` for an entry the menu never shows for `target`.
pub fn tip(target: &Target, action: &Action) -> Option<String> {
    let noun = match target {
        Target::Body(_) => "body".to_string(),
        Target::Mesh(_) => "mesh".to_string(),
        Target::Surface(_) => "surface".to_string(),
        Target::Def(def, _) => def.label().to_lowercase(),
        Target::Seed(_) => "seed".to_string(),
        Target::GlobalSize => "global size".to_string(),
        Target::View(_) => Saved::View.label().to_lowercase(),
        Target::Render(_) => Saved::Render.label().to_lowercase(),
        Target::RigidWall { .. } => "rigid wall".to_string(),
        Target::SubGeometry(g) => g.entity.kind().to_string(),
        Target::MeshEntity(Item::Node(_), _) => "node".to_string(),
        Target::MeshEntity(Item::Face(_), _) => "element face".to_string(),
        Target::MeshEntity(Item::Edge(_), _) => "element edge".to_string(),
        Target::MeshEntity(..) => "element".to_string(),
        Target::MultiSelection { .. } => "selection".to_string(),
        Target::ViewportBackground => "viewport".to_string(),
        Target::Part { .. } => "part".to_string(),
    };
    let tip = match (action, target) {
        (Action::Edit, Target::Render(_)) => format!("Change this {noun} in its form: saving replaces it"),
        (Action::Edit, Target::Def(..) | Target::Seed(_) | Target::GlobalSize | Target::RigidWall { .. }) => {
            format!("Change this {noun} in its form")
        }
        (Action::Apply, Target::Def(..)) => format!("Apply this {noun} to the mesh, in its form"),
        (Action::Rename, Target::Def(..)) => format!("Rename this {noun}: every definition that refers to it follows"),
        (Action::Duplicate, Target::Def(..)) => format!("Make a new {noun} like this one, in its form"),
        (Action::Suppress(true), Target::Def(..)) => format!("Keep this {noun}, but leave it out of the model"),
        (Action::Suppress(false), Target::Def(..)) => format!("Bring this {noun} back into the model"),
        (Action::Restore, Target::View(_)) => "Show the model as this view saved it".to_string(),
        (Action::Hide, Target::Body(_) | Target::Surface(_) | Target::Def(..)) => format!("Hide this {noun} in the viewport"),
        (Action::Show, Target::Body(_) | Target::Surface(_) | Target::Def(..)) => format!("Show this {noun} in the viewport"),
        (Action::Isolate, Target::MultiSelection { .. }) => "Show only the bodies of the selection".to_string(),
        (Action::Isolate, Target::Body(_) | Target::Surface(_) | Target::Def(..)) => format!("Show only this {noun}"),
        (Action::Wireframe(true), _) => "Draw this body's mesh as its element edges only, to see what lies behind it".to_string(),
        (Action::Wireframe(false), _) => "Draw this body's mesh shaded again".to_string(),
        (Action::Hide, Target::Part { .. }) => "Hide the bodies of this part in the viewport".to_string(),
        (Action::Show, Target::Part { .. }) => "Show the bodies of this part in the viewport".to_string(),
        (Action::Isolate, Target::Part { .. }) => "Show only the bodies of this part".to_string(),
        (Action::MeshPart, Target::Part { .. }) => "Mesh this part's bodies, in the mesher's form".to_string(),
        (Action::FitPart, Target::Part { .. }) => "Frame this part's bodies in the viewport".to_string(),
        (Action::Rename, Target::Part { instance: Some(_), .. }) => "Rename this instance, in its form".to_string(),
        (Action::Rename, Target::Part { .. }) => "Rename this part on every instance of it, in its form".to_string(),
        (Action::AssignMaterial, Target::Part { .. }) => "Give this part's bodies a section with a material, in its form".to_string(),
        (Action::CreateSet, Target::Part { .. }) => "Make a set whose members are this part's bodies".to_string(),
        (Action::SelectInstances, Target::Part { .. }) => "Select the bodies of every instance of this part".to_string(),
        (Action::SelectMesh, Target::Mesh(_)) => {
            "Select the elements, element faces or nodes of this mesh, as the selection filter picks".to_string()
        }
        (Action::SelectMesh, Target::Body(_) | Target::SubGeometry(_)) => {
            format!("Select the mesh on this {noun}, of the kind the selection filter picks (else its elements, element faces or nodes)")
        }
        (Action::ShowAll, _) => "Show everything that is hidden".to_string(),
        (Action::FitView, _) => "Frame everything drawn in the viewport".to_string(),
        (Action::Active { step, .. }, Target::Def(..)) => format!("Apply this {noun} in step {step}, or leave it out of that step"),
        (Action::Delete, Target::Mesh(body)) => format!("Remove the mesh of {body}. Undo restores it."),
        (Action::Delete, Target::Def(..)) => format!("Delete this {noun}: asks first, listing what uses it (Delete key)"),
        (Action::Delete, Target::View(_) | Target::Render(_)) => format!("Delete this {noun}: asks first"),
        (Action::Delete, Target::MeshEntity(Item::Node(_), false)) => return None,
        (Action::Delete, Target::Seed(_) | Target::GlobalSize | Target::RigidWall { .. } | Target::MeshEntity(..)) => {
            format!("Delete this {noun} (undo brings it back)")
        }
        (Action::CheckGeometry, Target::Body(_) | Target::SubGeometry(_)) => "Find short edges, small faces and slivers before meshing".to_string(),
        (Action::RebuildSet, Target::Def(Def::Set, _)) => {
            "Drop the labels a remesh left behind and pick geometry instead, which survives remeshing".to_string()
        }
        (Action::VerifySet, Target::Def(Def::Set, _)) => "Check the quality of the elements of this set".to_string(),
        (Action::InspectQuality, Target::Mesh(_)) => "Element quality of the whole mesh: validity, skewness and aspect ratios".to_string(),
        (Action::InspectQuality, Target::MeshEntity(..) | Target::MultiSelection { .. }) => {
            format!("Element quality of the elements of this {noun}")
        }
        (Action::CreateSet, Target::Body(_) | Target::SubGeometry(_) | Target::MeshEntity(..)) => {
            format!("Make a set whose members are this {noun}")
        }
        (Action::AssignMaterial, Target::Body(_) | Target::SubGeometry(_) | Target::MeshEntity(..) | Target::MultiSelection { .. }) => {
            format!("Give this {noun} a section with a material, in its form")
        }
        (Action::AssignMaterial, Target::Def(Def::Set, _)) => "Give the members of this set a section with a material, in its form".to_string(),
        (Action::SeedGeometry, Target::SubGeometry(_)) => format!("Set how many elements this {noun} gets, in its form"),
        (Action::Transform, Target::MeshEntity(..) | Target::MultiSelection { .. }) => format!("Move the nodes of this {noun}, in its form"),
        (Action::CreateDatumPoint, Target::SubGeometry(_) | Target::MeshEntity(..)) => format!("Make a datum point at this {noun}, in its form"),
        (Action::ExportStl, Target::Mesh(_)) => "Write the outer surface of the mesh to an STL file".to_string(),
        _ => return None,
    };
    Some(tip)
}

/// The hover text of `action` on `target` when the menu shows it disabled, in words; `None`
/// when the menu never disables it. Edit… is disabled for a kind that cannot be edited, and
/// for a rigid wall its step no longer has.
pub fn disabled_tip(target: &Target, action: &Action) -> Option<&'static str> {
    match (action, target) {
        (Action::Edit, Target::Def(..)) => Some("Not editable: delete it and make it again"),
        (Action::Edit, Target::RigidWall { .. }) => Some("Its step no longer has this rigid wall"),
        _ => None,
    }
}

fn push_entry(items: &mut Vec<kit::Item>, target: &Target, enabled: bool, id: &str, label: &str, action: Action) {
    let hover = if enabled { tip(target, &action) } else { disabled_tip(target, &action).map(str::to_string) };
    items.push(kit::Item { tip: hover, ..kit::Item::action(id, label, "").on(enabled) });
}

/// The finite-volume step that names fluid region `region`, the one a solve of the region runs.
pub fn region_step(app: &ModelApp, region: &str) -> Option<String> {
    app.session.model.steps().iter().find(|st| st.procedure.fluid_region() == Some(region)).map(|st| st.name.clone())
}

/// The name of a definition target.
fn target_name(target: &Target) -> Option<&str> {
    match target {
        Target::Def(_, name) => Some(name.as_str()),
        _ => None,
    }
}

/// Whether command `id` can run in the session: an entry that opens its form is offered only then.
fn runnable(app: &ModelApp, id: &str) -> bool {
    fieldcraft_engine::find_command(id).is_some_and(|spec| app.availability(spec).is_ok())
}

/// Whether the model has a material for a section to name: the set a section covers is made by
/// the form from the clicked entity, so a missing set is no reason to hide the entry.
fn has_material(app: &ModelApp) -> bool {
    fieldcraft_engine::requirement::Requirement::Material.met(&app.session)
}

/// The kinds `Duplicate…` offers: those whose create command takes the parameters their edit
/// command shows (the definition commands, and the datums).
fn duplicable(def: Def) -> bool {
    matches!(
        def,
        Def::Set
            | Def::Material
            | Def::Section
            | Def::BoundaryCondition
            | Def::Load
            | Def::ReferencePoint
            | Def::Coupling
            | Def::FluidDomain
            | Def::Mass
            | Def::Spring
            | Def::Datum
    )
}

/// The menu's entries for `target` as the kit's menu items, each with its hover text; [`picked`]
/// reads the one chosen.
pub fn items(app: &ModelApp, target: &Target) -> Vec<kit::Item> {
    let mut items = Vec::new();
    if let Some(all) = several(app, target) {
        let tip = Some("Delete every item selected in the browser.".to_string());
        let label = format!("Delete {} Items…", all.len());
        return vec![kit::Item { tip, danger: true, ..kit::Item::action("delete", &label, "") }];
    }

    match target {
        Target::Def(def, name) => {
            push_entry(&mut items, target, def.edit_command(&app.session.model, name).is_some(), "edit", "Edit…", Action::Edit);
            if def.apply(&app.session.model, name).is_some() {
                push_entry(&mut items, target, true, "apply", "Apply…", Action::Apply);
            }
            if def.rename_kind().is_some() {
                push_entry(&mut items, target, true, "rename", "Rename…", Action::Rename);
            }
            if duplicable(*def) && !(*def == Def::Set && stale_set(app, name)) {
                push_entry(&mut items, target, true, "duplicate", "Duplicate…", Action::Duplicate);
            }
            if let Some((_, suppressed)) = suppression(app, *def, name) {
                let (id, label) = if suppressed { ("unsuppress", "Unsuppress") } else { ("suppress", "Suppress") };
                push_entry(&mut items, target, true, id, label, Action::Suppress(!suppressed));
            }
            if *def == Def::FluidRegion && runnable(app, "model.fluid_region.check") {
                push_entry(&mut items, target, true, "check_region", "Check…", Action::CheckRegion);
            }
            if *def == Def::FluidRegion && region_step(app, name).is_some() && runnable(app, "solve.fluid") {
                push_entry(&mut items, target, true, "solve_region", "Solve…", Action::SolveRegion);
            }
            if *def == Def::Set && stale_set(app, name) {
                push_entry(&mut items, target, true, "rebuild_set", "Rebuild from Geometry…", Action::RebuildSet);
            }
            if *def == Def::Set && runnable(app, "mesh.verify") {
                push_entry(&mut items, target, true, "verify_set", "Verify Set…", Action::VerifySet);
            }
            if *def == Def::Set && has_material(app) {
                push_entry(&mut items, target, true, "assign_material", "Assign Material…", Action::AssignMaterial);
            }
        }
        Target::Seed(_) | Target::GlobalSize | Target::Render(_) => push_entry(&mut items, target, true, "edit", "Edit…", Action::Edit),
        Target::View(_) => push_entry(&mut items, target, true, "restore", "Restore", Action::Restore),
        Target::RigidWall { step, index } => {
            push_entry(&mut items, target, rigid_wall_params(app, step, *index).is_some(), "edit", "Edit…", Action::Edit);
        }
        Target::Body(_) | Target::SubGeometry(_) => {
            if mesh_geometry(app, target).is_some() {
                push_entry(&mut items, target, true, "select_mesh", "Select Mesh on This", Action::SelectMesh);
            }
            if runnable(app, "geometry.check") {
                push_entry(&mut items, target, true, "check_geometry", "Check Geometry…", Action::CheckGeometry);
            }
            if let Target::SubGeometry(g) = target {
                match g.entity {
                    Entity::Face(_) if runnable(app, "mesh.seed.face") => {
                        push_entry(&mut items, target, true, "seed_geom", "Seed Face…", Action::SeedGeometry);
                    }
                    Entity::Edge(_) if runnable(app, "mesh.seed.edge") => {
                        push_entry(&mut items, target, true, "seed_geom", "Seed Edge…", Action::SeedGeometry);
                    }
                    _ => {}
                }
            }
            push_entry(&mut items, target, true, "create_set", "Create Set…", Action::CreateSet);
            if has_material(app) {
                push_entry(&mut items, target, true, "assign_material", "Assign Material…", Action::AssignMaterial);
            }
            if matches!(target, Target::SubGeometry(_)) {
                push_entry(&mut items, target, true, "create_datum_point", "Create Datum Point…", Action::CreateDatumPoint);
            }
        }
        Target::Mesh(_) => {
            if mesh_geometry(app, target).is_some() {
                push_entry(&mut items, target, true, "select_mesh", "Select Mesh", Action::SelectMesh);
            }
            push_entry(&mut items, target, true, "inspect_quality", "Inspect Quality…", Action::InspectQuality);
            push_entry(&mut items, target, true, "export_stl", "Export STL…", Action::ExportStl);
        }
        Target::MeshEntity(entity, _) => {
            let node = matches!(entity, Item::Node(_));
            if !node {
                push_entry(&mut items, target, true, "inspect_quality", "Inspect Quality…", Action::InspectQuality);
            }
            push_entry(&mut items, target, true, "create_set", "Create Set…", Action::CreateSet);
            if matches!(entity, Item::Element(_)) && has_material(app) {
                push_entry(&mut items, target, true, "assign_material", "Assign Material…", Action::AssignMaterial);
            }
            if node {
                push_entry(&mut items, target, true, "transform", "Move Nodes…", Action::Transform);
                push_entry(&mut items, target, true, "create_datum_point", "Create Datum Point…", Action::CreateDatumPoint);
            }
        }
        Target::MultiSelection { filter, .. } => {
            if matches!(filter, Some(Filter::Elements | Filter::Bodies | Filter::Faces)) && has_material(app) {
                push_entry(&mut items, target, true, "assign_material", "Assign Material…", Action::AssignMaterial);
            }
            if *filter == Some(Filter::Elements) {
                push_entry(&mut items, target, true, "inspect_quality", "Inspect Quality…", Action::InspectQuality);
            }
            if *filter == Some(Filter::Nodes) {
                push_entry(&mut items, target, true, "transform", "Move Nodes…", Action::Transform);
            }
        }
        Target::Part { .. } => return part_items(app, target),
        Target::Surface(_) | Target::ViewportBackground => {}
    }

    // The view: what the viewport hides and shows by item, and the camera.
    let first_view = items.len();
    if let Some(item) = view_item(app, target) {
        if app.session.shows(item.kind, &item.name) {
            push_entry(&mut items, target, true, "hide", "Hide", Action::Hide);
        } else {
            push_entry(&mut items, target, true, "show", "Show", Action::Show);
        }
        push_entry(&mut items, target, true, "isolate", "Isolate", Action::Isolate);
        // A meshed body's mesh may be drawn as wireframe while the others stay shaded.
        if item.kind == ItemKind::Body && !app.session.model.body_elements(&item.name).is_empty() {
            if app.session.wireframe.contains(&item.name) {
                push_entry(&mut items, target, true, "shaded", "Shaded", Action::Wireframe(false));
            } else {
                push_entry(&mut items, target, true, "wireframe", "Wireframe", Action::Wireframe(true));
            }
        }
    } else if matches!(target, Target::MultiSelection { bodies, .. } if !bodies.is_empty()) {
        push_entry(&mut items, target, true, "isolate", "Isolate Bodies", Action::Isolate);
    }
    push_entry(&mut items, target, true, "fit_view", "Fit View", Action::FitView);
    if !app.session.view.is_empty() {
        push_entry(&mut items, target, true, "show_all", "Show All", Action::ShowAll);
    }
    if first_view > 0 {
        items.insert(first_view, kit::Item::sep());
    }

    let steps: Vec<kit::Item> = activity(app, target)
        .into_iter()
        .map(|(step, on)| {
            let hover = tip(target, &Action::Active { step: step.clone(), active: !on });
            kit::Item { tip: hover, ..kit::Item::action(&format!("{ACTIVE}{step}"), &step, "").checked(on) }
        })
        .collect();
    if !steps.is_empty() {
        items.push(kit::Item::submenu("active_in_step", "Active in step", "model.step.activate", steps));
    }

    if let Some(hover) = tip(target, &Action::Delete) {
        items.push(kit::Item::sep());
        let label = match target {
            Target::Mesh(_) => "Delete Mesh".to_string(),
            Target::MeshEntity(Item::Node(n), _) => format!("Delete Node {n}"),
            Target::MeshEntity(Item::Element(e), _) => format!("Delete Element {e}"),
            Target::MeshEntity(Item::Face(f), _) => format!("Delete Element {}", f.element),
            Target::MeshEntity(Item::Edge(e), _) => format!("Delete Element {}", e.element),
            Target::Seed(_) | Target::GlobalSize | Target::RigidWall { .. } => "Delete".to_string(),
            _ => "Delete…".to_string(),
        };
        items.push(kit::Item { tip: Some(hover), danger: true, ..kit::Item::action("delete", &label, "") });
    }
    items
}

/// The definitions selected in the browser, when there are several and `target` is one of them: its
/// menu acts on them all.
fn several(app: &ModelApp, target: &Target) -> Option<Vec<(Def, String)>> {
    let Target::Def(kind, name) = target else { return None };
    if !app.is_selected(*kind, name) {
        return None;
    }
    Some(app.selected_definitions()).filter(|all| all.len() > 1)
}

/// Whether a part's bodies are shown (any of them): its Hide hides them, else Show shows them.
pub fn part_shown(app: &ModelApp, bodies: &[String]) -> bool {
    bodies.iter().any(|b| app.session.shows(ItemKind::Body, b))
}

/// A part's menu: the view (Hide or Show, Isolate, Zoom to part), what is made of its bodies
/// (mesh, section, set), its instances and name, then the entries still to come, greyed. The keys
/// shown (H, I, F, F2) are the ones a focused part row takes ([`crate::browser`]).
fn part_items(app: &ModelApp, target: &Target) -> Vec<kit::Item> {
    let Target::Part { bodies, component, instance, .. } = target else { return Vec::new() };
    let mut items = Vec::new();
    let keyed = |items: &mut Vec<kit::Item>, key: &str| {
        if let Some(last) = items.last_mut() {
            last.shortcut = key.to_string();
        }
    };
    if !bodies.is_empty() {
        if part_shown(app, bodies) {
            push_entry(&mut items, target, true, "hide", "Hide", Action::Hide);
        } else {
            push_entry(&mut items, target, true, "show", "Show", Action::Show);
        }
        keyed(&mut items, "H");
        push_entry(&mut items, target, true, "isolate", "Isolate", Action::Isolate);
        keyed(&mut items, "I");
        push_entry(&mut items, target, true, "fit_part", "Zoom to part", Action::FitPart);
        keyed(&mut items, "F");
        items.push(kit::Item::sep());
        if runnable(app, "mesh.tet.generate") {
            push_entry(&mut items, target, true, "mesh_part", "Mesh this part", Action::MeshPart);
        }
        if has_material(app) {
            push_entry(&mut items, target, true, "assign_material", "Section…", Action::AssignMaterial);
        }
        push_entry(&mut items, target, true, "create_set", "Make a set from it", Action::CreateSet);
    }
    if component.is_some() {
        items.push(kit::Item::sep());
        if instance.is_none() {
            push_entry(&mut items, target, true, "select_instances", "Select all instances", Action::SelectInstances);
        }
        push_entry(&mut items, target, true, "rename", "Rename", Action::Rename);
        keyed(&mut items, "F2");
    }
    items.push(kit::Item::sep());
    for id in PART_PLANNED {
        if let Some(c) = fieldcraft_engine::catalogue::find(id) {
            let tip = format!("{} (planned, {})", c.tip, c.milestone().unwrap_or("later"));
            items.push(kit::Item { tip: Some(tip), ..kit::Item::action(id, &format!("{}…", c.label), "").on(false) });
        }
    }
    items
}

/// The part entries still to come, greyed with their milestone (catalogue ids).
const PART_PLANNED: [&str; 2] = ["assembly.instance.move", "assembly.instance.pattern"];

/// The prefix of an "Active in step" row's id; the step's name follows.
const ACTIVE: &str = "active:";

/// The action of the menu entry `item` ([`items`]); a step's row turns its step on or off.
pub fn picked(item: &kit::Item) -> Option<Action> {
    Some(match item.id.as_str() {
        "edit" => Action::Edit,
        "apply" => Action::Apply,
        "rename" => Action::Rename,
        "duplicate" => Action::Duplicate,
        "suppress" => Action::Suppress(true),
        "unsuppress" => Action::Suppress(false),
        "restore" => Action::Restore,
        "hide" => Action::Hide,
        "show" => Action::Show,
        "isolate" => Action::Isolate,
        "wireframe" => Action::Wireframe(true),
        "shaded" => Action::Wireframe(false),
        "show_all" => Action::ShowAll,
        "fit_view" => Action::FitView,
        "delete" => Action::Delete,
        "check_geometry" => Action::CheckGeometry,
        "check_region" => Action::CheckRegion,
        "solve_region" => Action::SolveRegion,
        "verify_set" => Action::VerifySet,
        "rebuild_set" => Action::RebuildSet,
        "inspect_quality" => Action::InspectQuality,
        "create_set" => Action::CreateSet,
        "assign_material" => Action::AssignMaterial,
        "seed_geom" => Action::SeedGeometry,
        "transform" => Action::Transform,
        "create_datum_point" => Action::CreateDatumPoint,
        "export_stl" => Action::ExportStl,
        "mesh_part" => Action::MeshPart,
        "fit_part" => Action::FitPart,
        "select_instances" => Action::SelectInstances,
        "select_mesh" => Action::SelectMesh,
        id => Action::Active { step: id.strip_prefix(ACTIVE)?.to_string(), active: !item.checked? },
    })
}

/// Whether a remesh left set `name` with labels of the mesh it replaced.
fn stale_set(app: &ModelApp, name: &str) -> bool {
    app.session.model.set(name).is_some_and(|s| s.stale.is_some())
}

/// The create form of definition `name` of `def`, filled in from it under a name not taken: its
/// edit form's parameters (already in the display units) with the new name. `None` for a kind
/// that is not [`duplicable`], a set a remesh marked stale (the copy would hold its dead labels
/// without the mark), or when it is gone.
pub fn duplicate_form(app: &ModelApp, def: Def, name: &str) -> Option<(String, Value)> {
    if !duplicable(def) || (def == Def::Set && stale_set(app, name)) {
        return None;
    }
    let (edit, mut params) = app.def_edit(def, name)?;
    let create = match def {
        Def::Datum => edit.strip_suffix(".edit")?.to_string(),
        _ => def.command("create"),
    };
    let copy = std::iter::once(format!("{name}_copy"))
        .chain((2..100_000).map(|k| format!("{name}_copy{k}")))
        .find(|n| !def.exists(&app.session.model, n))?;
    params.as_object_mut()?.insert("name".into(), json!(copy));
    Some((create, params))
}

/// Make the picked entity of `target` (a part: its bodies) the selection (several selected items
/// stay as they are): the forms that take the selection ([`ModelApp::use_selection_in_dialog`])
/// read it.
fn select_target(app: &mut ModelApp, target: &Target) {
    if let Target::Part { bodies, .. } = target {
        select_bodies(app, bodies.iter().cloned());
    } else if let Some(item) = target.picked() {
        app.select([item], Mode::Replace);
    }
}

/// The geometry Select Mesh on This selects the mesh on: a body, face, edge or vertex of
/// `target` that the mesh carries tags of (a mesh row stands for its body).
pub(crate) fn mesh_geometry(app: &ModelApp, target: &Target) -> Option<GeometryRef> {
    let c = app.session.model.classification();
    match target {
        Target::Body(body) | Target::Mesh(body) => GeometryRef::body(body.clone()).ok().filter(|_| c.body_dimension(body).is_some()),
        Target::SubGeometry(g) => Some(g.clone()).filter(|g| !c.tags_selected_by(g).is_empty()),
        _ => None,
    }
}

/// Make these whole bodies the selection.
pub fn select_bodies(app: &mut ModelApp, bodies: impl IntoIterator<Item = String>) {
    app.select(bodies.into_iter().map(|body| Item::Geometry(GeometryRef { body, entity: Entity::Body })), Mode::Replace);
}

/// Open `command`'s form with the selection put in it, as its Use selection button does.
fn open_with_selection(app: &mut ModelApp, command: &str) {
    app.open_form(command, json!({}));
    if let Err(e) = app.use_selection_in_dialog() {
        app.set_status(e, true);
    }
}

/// The labels of the selected items of one kind (`nodes` or `elements`), for a command that
/// takes labels.
fn selected_labels(app: &ModelApp, key: &str) -> Vec<Value> {
    match app.pick.selection.params().get(key) {
        Some(Value::Array(labels)) => labels.clone(),
        _ => Vec::new(),
    }
}

/// Do what the menu entry chosen asks.
pub fn apply(app: &mut ModelApp, target: Target, action: Action) {
    let items = |app: &ModelApp, t: &Target| json!({"items": view_items(app, t)});
    // Errors show in the status bar.
    let _ = match action {
        Action::Edit => {
            if let Target::Def(def, name) = &target
                && let Some((command, params)) = app.def_edit(*def, name)
            {
                app.select_definition(Some((*def, name.clone())));
                app.open_form(&command, params);
            }
            if let Target::Seed(on) = &target
                && let Some(params) = app.seed(on).and_then(|s| seed_params(s, app.session.units()))
            {
                let command = seed_command(on);
                app.select_seed(on.clone());
                app.open_form(command, params);
            }
            if target == Target::GlobalSize {
                let params = app.global_size_params();
                app.open_form("mesh.size.global", params);
            }
            if let Target::Render(name) = &target
                && let Some(params) = render_params(app, name)
            {
                app.open_form("results.render.save", params);
            }
            if let Target::RigidWall { step, index } = &target
                && let Some(params) = rigid_wall_params(app, step, *index)
            {
                app.open_form("interaction.rigid_wall.edit", params);
            }
            Ok(Value::Null)
        }
        Action::Apply => {
            if let Target::Def(def, name) = &target
                && let Some((command, params)) = def.apply(&app.session.model, name)
            {
                app.select_definition(Some((*def, name.clone())));
                app.open_form(command, params);
            }
            Ok(Value::Null)
        }
        Action::Restore => match &target {
            Target::View(name) => app.run("view.restore", json!({"name": name})),
            _ => Ok(Value::Null),
        },
        Action::Rename => {
            match &target {
                Target::Part { instance: Some(id), .. } => app.open_form("assembly.instance.rename", json!({"instance": id})),
                Target::Part { component: Some(c), .. } => app.open_form("assembly.instance.rename", json!({"component": c})),
                _ => {}
            }
            if let Target::Def(def, name) = &target
                && let Some(kind) = def.rename_kind()
            {
                app.select_definition(Some((*def, name.clone())));
                app.open_form("model.rename", json!({"kind": kind, "from": name, "to": name}));
            }
            Ok(Value::Null)
        }
        Action::Duplicate => {
            if let Target::Def(def, name) = &target
                && let Some((command, params)) = duplicate_form(app, *def, name)
            {
                app.open_form(&command, params);
            }
            Ok(Value::Null)
        }
        Action::Suppress(on) => match &target {
            Target::Def(def, name) => match suppression(app, *def, name) {
                Some((command, _)) => app.run_or_ask(command, json!({"name": name, "suppressed": on})),
                None => Ok(Value::Null),
            },
            _ => Ok(Value::Null),
        },
        Action::Hide => {
            let hidden = items(&*app, &target);
            app.run("view.hide", hidden)
        }
        Action::Show => {
            let shown = items(&*app, &target);
            app.run("view.show", shown)
        }
        Action::Isolate => match &target {
            Target::MultiSelection { bodies, .. } => {
                let shown: Vec<ViewItem> = bodies.iter().map(|b| ViewItem { kind: ItemKind::Body, name: b.clone() }).collect();
                app.run("view.isolate", json!({"items": shown}))
            }
            // A mesh isolated is its body alone, framed.
            Target::Mesh(_) => {
                let shown = items(&*app, &target);
                let isolated = app.run("view.isolate", shown);
                if isolated.is_ok() {
                    app.fit_view();
                }
                isolated
            }
            _ => {
                let shown = items(&*app, &target);
                app.run("view.isolate", shown)
            }
        },
        Action::Wireframe(on) => match view_item(app, &target) {
            Some(item) if item.kind == ItemKind::Body => app.run("view.wireframe", json!({"bodies": [item.name], "on": on})),
            _ => Ok(Value::Null),
        },
        Action::ShowAll => app.run("view.show_all", json!({})),
        Action::FitView => {
            app.fit_view();
            Ok(Value::Null)
        }
        Action::CheckGeometry => {
            let body = match &target {
                Target::Body(b) => Some(b),
                Target::SubGeometry(g) => Some(&g.body),
                _ => None,
            };
            if let Some(body) = body {
                app.open_form("geometry.check", json!({"body": body}));
            }
            Ok(Value::Null)
        }
        Action::CheckRegion => match &target {
            Target::Def(Def::FluidRegion, name) => app.run("model.fluid_region.check", json!({"region": name})),
            _ => Ok(Value::Null),
        },
        Action::SolveRegion => match (&target, region_step(app, target_name(&target).unwrap_or_default())) {
            (Target::Def(Def::FluidRegion, _), Some(step)) => app.run("solve.fluid", json!({"step": step})),
            _ => Ok(Value::Null),
        },
        Action::RebuildSet => {
            if let Target::Def(Def::Set, name) = &target
                && let Some((command, mut params)) = app.def_edit(Def::Set, name)
            {
                if let Some(o) = params.as_object_mut() {
                    o.retain(|key, _| key == "name" || key == "geometry");
                }
                // The view keeps no highlight of what the labels name now: a pick starts afresh.
                app.select_definition(None);
                app.clear_selection();
                app.open_form(&command, params);
                app.pick.tool.rebuild = app.dialog.as_ref().map(|d| d.opening);
            }
            Ok(Value::Null)
        }
        Action::VerifySet => {
            if let Target::Def(Def::Set, name) = &target {
                app.open_form("mesh.verify", json!({"set": name}));
            }
            Ok(Value::Null)
        }
        Action::InspectQuality => {
            let elements = match &target {
                Target::MeshEntity(Item::Element(e), _) => vec![json!(e)],
                Target::MeshEntity(Item::Face(f), _) => vec![json!(f.element)],
                Target::MeshEntity(Item::Edge(e), _) => vec![json!(e.element)],
                Target::MultiSelection { .. } => selected_labels(app, "elements"),
                _ => Vec::new(),
            };
            let params = if elements.is_empty() { json!({}) } else { json!({"elements": elements}) };
            app.open_form("mesh.quality", params);
            Ok(Value::Null)
        }
        Action::CreateSet => {
            select_target(app, &target);
            if let Err(e) = app.create_set_from_selection() {
                app.set_status(e, true);
            }
            Ok(Value::Null)
        }
        Action::AssignMaterial => {
            if let Target::Def(Def::Set, name) = &target {
                app.open_form("model.section.create", json!({"set": name}));
            } else {
                select_target(app, &target);
                open_with_selection(app, "model.section.create");
            }
            Ok(Value::Null)
        }
        Action::SeedGeometry => {
            if let Target::SubGeometry(g) = &target {
                select_target(app, &target);
                open_with_selection(app, seed_command(g));
            }
            Ok(Value::Null)
        }
        Action::Transform => {
            let nodes = match &target {
                Target::MeshEntity(Item::Node(n), _) => vec![json!(n)],
                Target::MultiSelection { .. } => selected_labels(app, "nodes"),
                _ => Vec::new(),
            };
            if !nodes.is_empty() {
                app.open_form("mesh.node.move", json!({"nodes": nodes}));
            }
            Ok(Value::Null)
        }
        Action::CreateDatumPoint => {
            select_target(app, &target);
            open_with_selection(app, "geometry.datum.point");
            Ok(Value::Null)
        }
        Action::ExportStl => {
            app.open_form("mesh.export.stl", json!({}));
            Ok(Value::Null)
        }
        Action::MeshPart => {
            if let Target::Part { bodies, .. } = &target {
                match bodies.as_slice() {
                    [] => {}
                    [body] => app.open_form("mesh.tet.generate", json!({"body": body})),
                    several => app.open_form("mesh.tet.generate", json!({"bodies": several})),
                }
            }
            Ok(Value::Null)
        }
        Action::FitPart => {
            if let Target::Part { bodies, .. } = &target
                && let Err(e) = app.fit_bodies(bodies)
            {
                app.set_status(e, true);
            }
            Ok(Value::Null)
        }
        Action::SelectMesh => {
            if let Some(on) = mesh_geometry(app, &target) {
                app.select_mesh_on(on, Mode::Replace);
            }
            Ok(Value::Null)
        }
        Action::SelectInstances => {
            if let Target::Part { component: Some(c), .. } = &target {
                let bodies: Vec<String> =
                    app.session.model.instances().iter().filter(|i| &i.component == c).flat_map(|i| i.bodies.iter().cloned()).collect();
                select_bodies(app, bodies);
            }
            Ok(Value::Null)
        }
        Action::Active { step, active } => match target {
            Target::Def(def @ (Def::BoundaryCondition | Def::Load), name) => {
                let key = if def == Def::Load { "loads" } else { "boundary_conditions" };
                app.run("model.step.activate", json!({"step": step, key: [name], "active": active}))
            }
            _ => Ok(Value::Null),
        },
        Action::Delete => match target {
            Target::Mesh(body) => app.run_once("mesh.clear", json!({"bodies": [body]})),
            Target::Def(def, name) => {
                match several(app, &Target::Def(def, name.clone())) {
                    Some(all) => app.ask_delete_many(all),
                    None => app.ask_delete(def, &name),
                }
                Ok(Value::Null)
            }
            Target::Seed(on) => app.run("mesh.seed.clear", json!({seed_key(&on): [on]})),
            Target::GlobalSize => app.run("mesh.size.global.clear", json!({})),
            Target::View(name) => {
                app.ask_delete_saved(Saved::View, &name);
                Ok(Value::Null)
            }
            Target::Render(name) => {
                app.ask_delete_saved(Saved::Render, &name);
                Ok(Value::Null)
            }
            Target::RigidWall { step, index } => app.run("interaction.rigid_wall.delete", json!({"step": step, "index": index})),
            Target::MeshEntity(Item::Node(n), _) => app.run("mesh.node.remove", json!({"label": n})),
            Target::MeshEntity(Item::Element(e), _) => app.run("mesh.element.remove", json!({"label": e})),
            Target::MeshEntity(Item::Face(f), _) => app.run("mesh.element.remove", json!({"label": f.element})),
            Target::MeshEntity(Item::Edge(e), _) => app.run("mesh.element.remove", json!({"label": e.element})),
            Target::MeshEntity(Item::Geometry(_), _)
            | Target::Body(_)
            | Target::Surface(_)
            | Target::SubGeometry(_)
            | Target::MultiSelection { .. }
            | Target::ViewportBackground
            | Target::Part { .. } => Ok(Value::Null),
        },
    };
}

/// The command that suppresses `name` of `kind` (a datum or a partition), and whether it is
/// suppressed now.
fn suppression(app: &ModelApp, kind: Def, name: &str) -> Option<(&'static str, bool)> {
    let model = &app.session.model;
    match kind {
        Def::Datum => Some(("geometry.datum.suppress", model.datum_suppressed(name))),
        Def::Partition => Some(("geometry.partition.suppress", model.partitions().iter().find(|p| p.name == name)?.suppressed)),
        _ => None,
    }
}

/// The command that seeds what `on` names: `mesh.seed.face` for a face, else `mesh.seed.edge`.
pub fn seed_command(on: &fieldcraft_model::GeometryRef) -> &'static str {
    if matches!(on.entity, fieldcraft_model::Entity::Face(_)) { "mesh.seed.face" } else { "mesh.seed.edge" }
}

/// The parameter [`seed_command`] and `mesh.seed.clear` name `on` in: `faces` or `edges`.
fn seed_key(on: &fieldcraft_model::GeometryRef) -> String {
    format!("{}s", on.entity.kind())
}

/// The parameters of [`seed_command`] that make `seed` as it is, in `units`: its edit form,
/// filled in.
pub fn seed_params(seed: &fieldcraft_model::Seed, units: &fieldcraft_model::DisplaySystem) -> Option<Value> {
    let mut v = serde_json::to_value(seed).ok()?;
    let o = v.as_object_mut()?;
    let on = o.remove(seed.on.entity.kind())?;
    o.insert(seed_key(&seed.on), json!([on]));
    fieldcraft_engine::units::shown_params(seed_command(&seed.on), &v, units).ok()
}

/// `interaction.rigid_wall.edit`'s parameters that keep wall `index` of explicit step `step` as it
/// is, in the display units (its form, filled in); `None` when it is gone.
fn rigid_wall_params(app: &ModelApp, step: &str, index: usize) -> Option<Value> {
    let fieldcraft_model::Procedure::ExplicitDynamic(e) = &app.session.model.step(step)?.procedure else { return None };
    let mut v = serde_json::to_value(e.rigid_walls.get(index)?).ok()?;
    let o = v.as_object_mut()?;
    o.insert("step".into(), json!(step));
    o.insert("index".into(), json!(index));
    fieldcraft_engine::units::shown_params("interaction.rigid_wall.edit", &v, app.session.units()).ok()
}

/// `results.render.save`'s parameters that make render `name` as it is (its form, filled in).
fn render_params(app: &ModelApp, name: &str) -> Option<Value> {
    let v = serde_json::to_value(app.session.view.render(name)?).ok()?;
    fieldcraft_engine::units::shown_params("results.render.save", &v, app.session.units()).ok()
}

/// What the session keeps beside the model's definitions (view state, never undone).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Saved {
    View,
    Render,
}

impl Saved {
    pub fn label(self) -> &'static str {
        match self {
            Saved::View => "Saved view",
            Saved::Render => "Render",
        }
    }

    /// The command that deletes one.
    pub fn command(self) -> &'static str {
        match self {
            Saved::View => "view.delete",
            Saved::Render => "results.render.delete",
        }
    }
}

/// What a deletion deletes: a model definition, or a saved view or render.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(untagged)]
pub enum Deletable {
    Def(Def),
    Saved(Saved),
}

impl Deletable {
    fn label(self) -> &'static str {
        match self {
            Deletable::Def(d) => d.label(),
            Deletable::Saved(s) => s.label(),
        }
    }

    /// The command that deletes `name`, and its parameters.
    fn command(self, name: &str) -> (String, Value) {
        match self {
            Deletable::Def(d) => (d.command("delete"), d.delete_params(name)),
            Deletable::Saved(s) => (s.command().to_string(), json!({"name": name})),
        }
    }
}

/// The question a deletion asks ([`crate::files::Prompt::Delete`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeleteAsk {
    pub kind: Deletable,
    pub name: String,
    /// What uses it.
    pub users: Vec<String>,
    /// For a boundary condition or load in use: the steps it is active in, where deactivating it
    /// lets it go.
    pub steps: Vec<String>,
}

impl DeleteAsk {
    /// Whether deleting goes ahead with its users: a datum's partitions are deleted with it; any
    /// other item in use is refused.
    pub fn cascades(&self) -> bool {
        self.kind == Deletable::Def(Def::Datum)
    }

    /// Whether it can be deleted at all.
    pub fn allowed(&self) -> bool {
        self.users.is_empty() || self.cascades()
    }

    /// The prompt's way to the fix when it is refused only for the steps it is active in:
    /// "Deactivate in step Load" ("… in 2 steps").
    pub fn deactivate_label(&self) -> Option<String> {
        if self.allowed() || self.steps.len() != self.users.len() {
            return None;
        }
        match self.steps.as_slice() {
            [one] => Some(format!("Deactivate in step {one}")),
            many => Some(format!("Deactivate in {} steps", many.len())),
        }
    }

    /// The question, in words.
    pub fn question(&self) -> String {
        let what = format!("{} `{}`", self.kind.label().to_lowercase(), self.name);
        match (self.users.is_empty(), self.cascades()) {
            (true, _) => format!("Delete {what}?"),
            (false, true) => format!("Delete {what} and what uses it: {}?", self.users.join(", ")),
            (false, false) => format!("{what} is used by {}: change or delete those first.", self.users.join(", ")),
        }
    }
}

/// The question the deletion of several definitions asks ([`crate::files::Prompt::DeleteMany`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DeleteManyAsk {
    /// What to delete, in an order that deletes each item after the selected ones that use it.
    pub items: Vec<(Def, String)>,
    /// The items in words, as [`Def::as_user`] says them.
    pub names: Vec<String>,
    /// What the datums among them take along: partitions and face splits that are not selected.
    pub cascaded: Vec<String>,
    /// Why it is refused: each item something outside the selection uses, and what.
    pub blocked: Vec<String>,
}

/// The items a question names one by one; it counts the rest.
const NAMED_ITEMS: usize = 12;

impl DeleteManyAsk {
    /// What deleting `items` takes.
    fn new(m: &fieldcraft_model::Model, items: Vec<(Def, String)>) -> DeleteManyAsk {
        let selected: std::collections::BTreeSet<String> = items.iter().map(|(kind, name)| kind.as_user(m, name)).collect();
        let (mut cascaded, mut blocked) = (Vec::new(), Vec::new());
        // Each item with the selected items that use it.
        let mut left: Vec<((Def, String), Vec<String>)> = Vec::new();
        for (kind, name) in items {
            let (within, outside): (Vec<String>, Vec<String>) = kind.users(m, &name).into_iter().partition(|u| selected.contains(u));
            if kind == Def::Datum {
                cascaded.extend(outside);
            } else if !outside.is_empty() {
                blocked.push(format!("{} is used by {}", kind.as_user(m, &name), outside.join(", ")));
            }
            left.push(((kind, name), within));
        }
        let mut ordered: Vec<(Def, String)> = Vec::new();
        while !left.is_empty() {
            let waiting: std::collections::BTreeSet<String> = left.iter().map(|((kind, name), _)| kind.as_user(m, name)).collect();
            let (free, held): (Vec<_>, Vec<_>) = left.into_iter().partition(|(_, users)| !users.iter().any(|u| waiting.contains(u)));
            let stuck = free.is_empty();
            ordered.extend(free.into_iter().map(|(item, _)| item));
            left = held;
            if stuck {
                // Items that use each other: their delete commands say why they are refused.
                ordered.extend(left.drain(..).map(|(item, _)| item));
            }
        }
        let names = ordered.iter().map(|(kind, name)| kind.as_user(m, name)).collect();
        DeleteManyAsk { items: ordered, names, cascaded, blocked }
    }

    pub fn allowed(&self) -> bool {
        self.blocked.is_empty()
    }

    /// The question, in words.
    pub fn question(&self) -> String {
        let short = |all: Vec<String>, separator: &str| {
            let more = all.len().saturating_sub(NAMED_ITEMS);
            let named = all.into_iter().take(NAMED_ITEMS).collect::<Vec<_>>().join(separator);
            if more > 0 { format!("{named} and {more} more") } else { named }
        };
        if !self.allowed() {
            return format!("{}: change or delete those first, or select them too.", short(self.blocked.clone(), "; "));
        }
        let names = short(self.names.clone(), ", ");
        let with = if self.cascaded.is_empty() { String::new() } else { format!(", and what uses them: {}", short(self.cascaded.clone(), ", ")) };
        format!("Delete {} items: {names}{with}?", self.items.len())
    }
}

impl ModelApp {
    /// Ask before deleting the definitions selected in the browser: one question for them all.
    pub fn ask_delete_many(&mut self, items: Vec<(Def, String)>) {
        self.prompt = Some(crate::files::Prompt::DeleteMany(DeleteManyAsk::new(&self.session.model, items)));
    }

    /// Answer [`crate::files::Prompt::DeleteMany`]: delete them one after the other, each by its own
    /// command, or leave them. A refusal stops there and shows in the status bar.
    pub fn answer_delete_many(&mut self, delete: bool) {
        let Some(crate::files::Prompt::DeleteMany(ask)) = self.prompt.clone() else { return };
        self.prompt = None;
        if !delete {
            return;
        }
        // The model may have changed since the question (a script, the control channel): what it
        // would delete now is asked again, not deleted as it was asked.
        let now = DeleteManyAsk::new(&self.session.model, ask.items.clone());
        if now.items != ask.items || now.cascaded != ask.cascaded || now.blocked != ask.blocked {
            self.prompt = Some(crate::files::Prompt::DeleteMany(now));
            return;
        }
        if !now.allowed() {
            return;
        }
        for (kind, name) in &ask.items {
            // One deleted with another (a partition with its datum) is gone already.
            if !kind.exists(&self.session.model, name) {
                continue;
            }
            let (command, mut params) = Deletable::Def(*kind).command(name);
            if *kind == Def::Datum && !kind.users(&self.session.model, name).is_empty() {
                params["cascade"] = json!(true);
            }
            if self.run(&command, params).is_err() {
                return;
            }
        }
        self.selected = None;
        self.also_selected = None;
    }

    /// Ask before deleting definition `name` of `kind` (the item menu's Delete…, the Delete key).
    pub fn ask_delete(&mut self, kind: Def, name: &str) {
        if !kind.exists(&self.session.model, name) {
            return;
        }
        let m = &self.session.model;
        let users = kind.users(m, name);
        let active = |s: &fieldcraft_model::Step| match kind {
            Def::BoundaryCondition => s.boundary_conditions.contains(name),
            Def::Load => s.loads.contains(name),
            _ => false,
        };
        let steps = m.steps().iter().filter(|s| active(s)).map(|s| s.name.clone()).collect();
        self.prompt = Some(crate::files::Prompt::Delete(DeleteAsk { kind: Deletable::Def(kind), name: name.to_string(), users, steps }));
    }

    /// Ask before deleting saved view or render `name` (the browser's item menu): view state is
    /// not undone. A view a render starts from is refused (delete the render first).
    pub fn ask_delete_saved(&mut self, kind: Saved, name: &str) {
        let view = &self.session.view;
        let users: Vec<String> = match kind {
            Saved::View if view.saved(name).is_some() => {
                view.renders.iter().filter(|r| r.view == name).map(|r| format!("render `{}`", r.name)).collect()
            }
            Saved::Render if view.render(name).is_some() => Vec::new(),
            Saved::View | Saved::Render => return,
        };
        self.prompt =
            Some(crate::files::Prompt::Delete(DeleteAsk { kind: Deletable::Saved(kind), name: name.to_string(), users, steps: Vec::new() }));
    }

    /// Answer [`crate::files::Prompt::Delete`] for a boundary condition or load in use with
    /// [`DeleteAsk::deactivate_label`]: switch it off in each step that uses it
    /// (`model.step.activate`), then ask again, now with Delete.
    pub fn answer_deactivate(&mut self) {
        let Some(crate::files::Prompt::Delete(ask)) = self.prompt.clone() else { return };
        let (Some(_), Deletable::Def(kind)) = (ask.deactivate_label(), ask.kind) else { return };
        let key = if kind == Def::Load { "loads" } else { "boundary_conditions" };
        self.prompt = None;
        for step in &ask.steps {
            if self.run("model.step.activate", json!({"step": step, key: [ask.name], "active": false})).is_err() {
                return;
            }
        }
        self.ask_delete(kind, &ask.name);
    }

    /// Answer [`crate::files::Prompt::Delete`]: delete (with its partitions, for a datum in use)
    /// or leave it.
    pub fn answer_delete(&mut self, delete: bool) {
        let Some(crate::files::Prompt::Delete(ask)) = self.prompt.clone() else { return };
        self.prompt = None;
        if !delete || !ask.allowed() {
            return;
        }
        let (command, mut params) = ask.kind.command(&ask.name);
        if ask.cascades() && !ask.users.is_empty() {
            params["cascade"] = json!(true);
        }
        if self.run(&command, params).is_ok()
            && let Deletable::Def(kind) = ask.kind
            && self.selected.as_ref() == Some(&(kind, ask.name))
        {
            self.selected = None;
            self.also_selected = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;
    use fieldcraft_model::{Entity, GeometryRef};
    use fieldcraft_render::StandardView;

    use super::*;
    use crate::viewport;

    /// A fluid region that no finite-volume step names has no step to solve it by.
    #[test]
    fn a_region_no_step_names_has_no_step_to_solve() {
        let mut app = ModelApp::new(Session::default());
        let air = fieldcraft_model::Material {
            density: Some(1.2),
            fluid: Some(fieldcraft_model::Fluid::Newtonian { viscosity: 1.8e-5 }),
            ..Default::default()
        };
        app.session.model.add_material("Air", air).unwrap();
        let region: fieldcraft_model::FluidRegion = serde_json::from_value(serde_json::json!({"material": "Air"})).unwrap();
        app.session.model.add_fluid_region("Wake", region).unwrap();
        assert_eq!(region_step(&app, "Wake"), None);
    }

    /// Every hover text the item menu and the viewport menu show says what the entry does in
    /// words: none names a command id (owner's rule: no command ids as UI text).
    #[test]
    fn hover_texts_name_no_command_id() {
        let ids: Vec<&str> = fieldcraft_engine::commands().iter().map(|c| c.id).collect();
        let on = |entity| fieldcraft_model::GeometryRef { body: "Plate".into(), entity };
        let targets = Def::ALL.iter().map(|d| Target::Def(*d, "A".into())).chain([
            Target::Body("Plate".into()),
            Target::Mesh("Plate".into()),
            Target::Surface("Skin".into()),
            Target::Seed(on(fieldcraft_model::Entity::Edge("E1".into()))),
            Target::Seed(on(fieldcraft_model::Entity::Face("F1".into()))),
            Target::View("Front".into()),
            Target::Render("Stress".into()),
            Target::RigidWall { step: "Crash".into(), index: 0 },
            Target::SubGeometry(on(fieldcraft_model::Entity::Face("F1".into()))),
            Target::SubGeometry(on(fieldcraft_model::Entity::Edge("E1".into()))),
            Target::MeshEntity(Item::Node(1), true),
            Target::MeshEntity(Item::Element(1), true),
            Target::MultiSelection { bodies: vec!["Plate".into()], filter: Some(Filter::Faces) },
            Target::ViewportBackground,
        ]);
        let actions = [
            Action::Edit,
            Action::Rename,
            Action::Duplicate,
            Action::FitView,
            Action::CheckGeometry,
            Action::VerifySet,
            Action::RebuildSet,
            Action::InspectQuality,
            Action::CreateSet,
            Action::AssignMaterial,
            Action::SeedGeometry,
            Action::Transform,
            Action::CreateDatumPoint,
            Action::ExportStl,
            Action::Suppress(true),
            Action::Suppress(false),
            Action::Hide,
            Action::Show,
            Action::Isolate,
            Action::ShowAll,
            Action::Active { step: "Load".into(), active: true },
            Action::Restore,
            Action::Apply,
            Action::Delete,
            Action::SelectMesh,
        ];
        let mut texts = vec![viewport::CREATE_SET_TIP.to_string()];
        for target in targets {
            texts.extend(actions.iter().filter_map(|a| tip(&target, a)));
            texts.extend(actions.iter().filter_map(|a| disabled_tip(&target, a)).map(str::to_string));
        }
        let named: Vec<(&str, &String)> = texts.iter().flat_map(|t| ids.iter().filter(|id| t.contains(**id)).map(move |id| (*id, t))).collect();
        assert!(named.is_empty(), "{named:?}");
        // Each Def and every target that can be deleted has a delete entry.
        assert!(Def::ALL.iter().all(|d| tip(&Target::Def(*d, "A".into()), &Action::Delete).is_some()));
        assert!(tip(&Target::Body("Plate".into()), &Action::Delete).is_none());
        assert!(tip(&Target::Mesh("Plate".into()), &Action::Delete).is_some());
    }

    /// The window a hover test draws, tall enough for the whole results panel.
    const SCREEN: egui::Vec2 = egui::vec2(1400.0, 1000.0);

    /// One frame of the whole window with `events`, with AccessKit on: every hover text the
    /// frame drew, as the descriptions the kit gives each widget's accessibility node, and the
    /// centre of each node by its label (what a test clicks). A hover the kit does not describe
    /// is not seen: one shown only while disabled, or on a widget with no node (`kit::text`).
    fn hover_frame(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) -> (Vec<String>, Vec<(String, egui::Pos2)>) {
        ctx.enable_accesskit();
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, SCREEN)), events, ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(ui.ctx());
            app.ui(ui);
        });
        out.textures_delta.clear();
        let nodes = out.platform_output.accesskit_update.iter().flat_map(|u| u.nodes.iter().map(|(_, n)| n));
        let (mut hovers, mut interactive, mut passive) = (Vec::new(), Vec::new(), Vec::new());
        for node in nodes {
            hovers.extend(node.description().map(str::to_string));
            if let (Some(label), Some(b)) = (node.label().or(node.value()), node.bounds()) {
                let ppp = f64::from(ctx.pixels_per_point());
                let entry = (label.to_string(), egui::pos2(((b.x0 + b.x1) / 2.0 / ppp) as f32, ((b.y0 + b.y1) / 2.0 / ppp) as f32));
                if node.role() == egui::accesskit::Role::Label {
                    passive.push(entry);
                } else {
                    interactive.push(entry);
                }
            }
        }
        interactive.extend(passive);
        (hovers, interactive)
    }

    /// A click with `button` at `at`: the press, then the release a frame later.
    fn click(at: egui::Pos2, button: egui::PointerButton) -> [Vec<egui::Event>; 2] {
        let press = |pressed| egui::Event::PointerButton { pos: at, button, pressed, modifiers: egui::Modifiers::NONE };
        [vec![egui::Event::PointerMoved(at), press(true)], vec![press(false)]]
    }

    /// Draws `app` a few frames, then for each of `clicks` (a layout region, a label, a button)
    /// clicks with the button on the widget with that label in that region and draws on; every
    /// hover text drawn.
    fn hovers_drawn(app: &mut ModelApp, ctx: &egui::Context, clicks: &[(&str, &str, egui::PointerButton)]) -> Vec<String> {
        let mut hovers = Vec::new();
        let mut labels = Vec::new();
        for _ in 0..3 {
            let (h, l) = hover_frame(app, ctx, Vec::new());
            hovers.extend(h);
            labels = l;
        }
        for (region, label, button) in clicks {
            let area = app.layout.get(*region).copied().unwrap_or_else(|| panic!("{region} not drawn"));
            let at = labels
                .iter()
                .find(|(l, at)| l == label && area.contains(*at))
                .map(|(_, at)| *at)
                .unwrap_or_else(|| panic!("{label} not drawn in {region}: {labels:?}"));
            for events in click(at, *button).into_iter().chain([Vec::new(), Vec::new()]) {
                let (h, l) = hover_frame(app, ctx, events);
                hovers.extend(h);
                labels = l;
            }
        }
        hovers
    }

    /// Every hover text the window draws says what its widget does in words: none names a
    /// command id (owner's rule: no command ids as UI text). Read from drawn frames (each
    /// widget's hover text is its accessibility description), across the browser, its item
    /// menu, the results panel with reactions, a probed node, saved views, the XY plot and
    /// streamlines, the Help menu and every Settings page, so a new hover that names an id fails here.
    #[test]
    fn no_drawn_hover_names_a_command_id() {
        let ids: Vec<&str> = fieldcraft_engine::commands().iter().map(|c| c.id).collect();
        let mut hovers = Vec::new();
        // A solved static model in a copy that updates itself: reactions, a probed node, a saved
        // view, the Help menu, and a boundary condition's item menu.
        let ctx = egui::Context::default();
        let (_tx, events) = crate::inbox::channel();
        let mut app = ModelApp::new(Session::default()).with_updates(crate::updates::UpdateHost {
            unsupported: None,
            automatic: false,
            start: Box::new(|_| {}),
            events,
            now: Box::new(|| 0),
            open_file: Box::new(|_| Ok(())),
        });
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.run("view.save", json!({"name": "Front"})).unwrap();
        app.probe_node(1).unwrap();
        app.ui.menu = Some("help".into());
        hovers.extend(hovers_drawn(
            &mut app,
            &ctx,
            &[
                ("context", "Views", egui::PointerButton::Primary),
                ("browser", "Loads & BCs", egui::PointerButton::Primary),
                ("browser", "Clamp", egui::PointerButton::Secondary),
            ],
        ));
        // Settings, every page.
        let ctx = egui::Context::default();
        let (_tx, events) = crate::inbox::channel();
        let mut app = ModelApp::new(Session::default()).with_updates(crate::updates::UpdateHost {
            unsupported: None,
            automatic: false,
            start: Box::new(|_| {}),
            events,
            now: Box::new(|| 0),
            open_file: Box::new(|_| Ok(())),
        });
        app.open_settings();
        hovers.extend(hovers_drawn(
            &mut app,
            &ctx,
            &[
                ("settings", "Privacy", egui::PointerButton::Primary),
                ("settings", "Updates", egui::PointerButton::Primary),
                ("settings", "General", egui::PointerButton::Primary),
            ],
        ));
        // An XY plot of an explicit step.
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.open_sample("impact");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.start("results.xy").unwrap();
        hovers.extend(hovers_drawn(&mut app, &ctx, &[]));
        // Streamlines from given seeds through a duct's flow.
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [2, 1, 0.125], "spacing": 0.125,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 20, "frames": 2}}},
        ]))
        .unwrap();
        app.run("solve.run", json!({})).unwrap();
        app.run("results.streamlines", json!({"seeds": [[0.5, 0.5, 0.0625]]})).unwrap();
        hovers.extend(hovers_drawn(&mut app, &ctx, &[]));
        // A form whose reference field offers to create what it needs (New Section's Material
        // with no material yet): the Create button's hover.
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.open_form("model.section.create", json!({}));
        hovers.extend(hovers_drawn(&mut app, &ctx, &[]));

        let named: Vec<(&str, &String)> = hovers.iter().flat_map(|t| ids.iter().filter(|id| t.contains(**id)).map(move |id| (*id, t))).collect();
        assert!(named.is_empty(), "{named:?}");
        // TODO(#1152 follow-up): the saved-views row's hover is not drawn by this scene, because the
        // kit's combo no longer exposes a non-shown row to accessibility here. Its source string is
        // checked for command ids instead, until the scene can open the list again.
        assert!(!ids.iter().any(|id| crate::results_panel::SAVED_VIEW_HOVER.contains(*id)), "{}", crate::results_panel::SAVED_VIEW_HOVER);
        // Nor is one a bare message id (a kit message the catalogue lacks reads as its id).
        let id_like = |t: &str| t.contains('.') && t.split('.').all(|w| !w.is_empty() && w.chars().all(|c| c.is_ascii_lowercase() || c == '_'));
        let bare: Vec<&String> = hovers.iter().filter(|t| id_like(t)).collect();
        assert!(bare.is_empty(), "{bare:?}");
        // Each scene drew what it is here for.
        for reached in [
            "Write the reaction sums to a CSV file",
            "Write the node's results to a CSV file",
            "Ask GitHub Releases whether a newer FieldCraft is published",
            "Rename this boundary condition: every definition that refers to it follows",
            "Write the series to a CSV file",
            "Streamlines from the inlet",
            "New Material: Materials › Material",
            "Numbers are shown and typed in these units",
            "Count the commands that scripts, the control channel and AI agents run",
            "At start-up, at most once a day",
        ] {
            assert!(hovers.iter().any(|h| h.starts_with(reached)), "{reached} not drawn: {hovers:?}");
        }
    }

    /// The plate design open in an app with a datum plane `Mid` cutting it (partition `Half`)
    /// and a datum point `P`, framed in an 800 × 600 viewport.
    fn plate() -> (ModelApp, std::path::PathBuf) {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-menu-{}-{:?}", std::process::id(), std::thread::current().id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("geometry.datum", json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        app.run("geometry.partition", json!({"name": "Half", "datum": "Mid"})).unwrap();
        // The partition hides its plane (#295); shown again here to be picked.
        app.run("view.show", json!({"items": [{"kind": "datum", "name": "Mid"}]})).unwrap();
        app.run("geometry.datum.point", json!({"name": "P", "by": {"type": "coordinates", "point": [0, 0, 0]}})).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(100.0, 50.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Iso);
        app.fit_view();
        (app, dir)
    }

    /// The Partition form highlights the bodies its plane would cut: a plane through the plate
    /// cuts it, one beyond it nothing, and listed bodies are those listed (#347).
    #[test]
    fn the_partition_form_names_the_bodies_it_would_cut() {
        let (mut app, dir) = plate();
        app.run("geometry.datum", json!({"name": "Far", "by": {"type": "offset", "plane": "yz", "offset": 1000}})).unwrap();
        app.run("geometry.datum", json!({"name": "Cut", "by": {"type": "offset", "plane": "xy", "offset": 1}})).unwrap();
        assert!(app.partition_preview().is_empty(), "no form, nothing");
        app.open_form("geometry.partition", json!({"name": "Q", "datum": "Cut"}));
        let cut = app.partition_preview();
        assert_eq!(cut.len(), 2, "both cells of Half: {cut:?}");
        app.open_form("geometry.partition", json!({"name": "Q", "datum": "Far"}));
        assert!(app.partition_preview().is_empty());
        let one = cut.first().cloned().unwrap();
        app.open_form("geometry.partition", json!({"name": "Q", "datum": "Cut", "bodies": [one.clone()]}));
        assert_eq!(app.partition_preview(), vec![one]);
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Rename… opens `model.rename` filled in; running it renames the datum, its partition
    /// follows and the browser keeps it selected under the new name (#290).
    #[test]
    fn rename_from_the_menu_follows_the_selection() {
        let (mut app, dir) = plate();
        apply(&mut app, Target::Def(Def::Datum, "Mid".into()), Action::Rename);
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.rename"));
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!((params["kind"].as_str(), params["from"].as_str()), (Some("datum"), Some("Mid")));
        app.dialog = None;
        app.run("model.rename", json!({"kind": "datum", "from": "Mid", "to": "Centre"})).unwrap();
        assert_eq!(app.selected, Some((Def::Datum, "Centre".to_string())));
        assert_eq!(app.session.model.partitions()[0].datum, "Centre");
        assert!(Def::Partition.rename_kind().is_none());
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Suppress and Unsuppress on a partition's and a datum's menu run their suppress commands:
    /// the cells merge back and come again; a suppressed datum is not drawn (#291).
    #[test]
    fn suppress_from_the_menu_merges_the_cells_back() {
        let (mut app, dir) = plate();
        let bodies = |app: &ModelApp| app.session.design.as_ref().map_or(0, |d| d.bodies.len());
        assert_eq!(bodies(&app), 2);
        apply(&mut app, Target::Def(Def::Partition, "Half".into()), Action::Suppress(true));
        assert_eq!(bodies(&app), 1, "{:?}", app.status);
        assert_eq!(suppression(&app, Def::Partition, "Half"), Some(("geometry.partition.suppress", true)));
        apply(&mut app, Target::Def(Def::Partition, "Half".into()), Action::Suppress(false));
        assert_eq!(bodies(&app), 2);
        apply(&mut app, Target::Def(Def::Datum, "Mid".into()), Action::Suppress(true));
        assert_eq!(bodies(&app), 1);
        let drawn = |app: &mut ModelApp| {
            let b = app.display().bounds;
            let mut s = fieldcraft_render::Scene::default();
            fieldcraft_render::glyphs::datums(&app.session.model, &b, &|_| true, None, &crate::theme::Tokens::dark().glyph_colors(), &mut s);
            s.labels.into_iter().map(|l| l.text).collect::<Vec<_>>()
        };
        assert_eq!(drawn(&mut app), ["P"], "the suppressed plane is not drawn");
        assert_eq!(suppression(&app, Def::Set, "x"), None);
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Suppressing a partition whose cell has a mesh asks first, as Partition does; Cancel keeps the
    /// cells and the mesh, Replace merges them back.
    #[test]
    fn suppressing_a_meshed_partition_asks_first() {
        let (mut app, dir) = plate();
        let cell = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]]);
        app.run("mesh.block", json!({"body": cell, "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        apply(&mut app, Target::Def(Def::Partition, "Half".into()), Action::Suppress(true));
        let Some(crate::files::Prompt::ReplaceMesh(r, Some(_))) = app.prompt.clone() else { panic!("no question: {:?}", app.prompt) };
        assert_eq!(r.question, format!("{cell} (8 hex8) has a mesh; suppressing Half merges it back into its body to mesh again. Replace it?"));
        app.answer_replace_mesh(false);
        assert_eq!((app.session.model.elements().len(), app.session.design.as_ref().unwrap().bodies.len()), (8, 2));
        apply(&mut app, Target::Def(Def::Partition, "Half".into()), Action::Suppress(true));
        app.answer_replace_mesh(true);
        assert_eq!((app.session.model.elements().len(), app.session.design.as_ref().unwrap().bodies.len()), (0, 1));
        let _ = std::fs::remove_dir_all(dir);
    }

    /// A screen point on datum `name`'s drawn lines.
    fn on_datum(app: &mut ModelApp, name: &str) -> egui::Pos2 {
        let bounds = app.display().bounds;
        let mut s = fieldcraft_render::Scene::default();
        fieldcraft_render::glyphs::datums(&app.session.model, &bounds, &|n| n == name, None, &crate::theme::Tokens::dark().glyph_colors(), &mut s);
        let l = s.lines[0];
        viewport::to_screen(app, (l.a + l.b) * 0.5).unwrap()
    }

    /// A body's mesh row isolates that body with its mesh, framed: the other bodies go, its
    /// elements stay drawn and fill the view.
    #[test]
    fn isolating_a_mesh_shows_its_body_and_mesh() {
        let (mut app, dir) = plate();
        let bodies: Vec<String> = app.session.design.as_ref().unwrap().bodies.iter().map(|b| b.name.clone()).collect();
        let (cell, other) = (bodies[0].clone(), bodies[1].clone());
        app.run("mesh.shell", json!({"kind": "quad4", "body": cell})).unwrap();
        let mesh = Target::Mesh(cell.clone());
        assert!(items(&app, &mesh).iter().any(|i| i.id == "isolate"), "the mesh row offers Isolate");
        apply(&mut app, mesh, Action::Isolate);
        assert!(app.session.shows(ItemKind::Body, &cell) && !app.session.shows(ItemKind::Body, &other));
        let drawn = app.display();
        assert!(!drawn.tris.is_empty() && !drawn.bounds.is_empty(), "the mesh is drawn");
        let centre = drawn.bounds.center();
        let at = viewport::to_screen(&app, centre).unwrap();
        assert!(app.viewport.rect.is_some_and(|r| r.contains(at)), "framed");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The menu's entries run the commands the ribbon, forms and scripts run; hiding is view
    /// state (nothing journalled) and a hidden item is not picked.
    #[test]
    fn menu_entries_run_the_same_commands_and_hidden_items_are_not_picked() {
        let (mut app, dir) = plate();
        let mid = Target::Def(Def::Datum, "Mid".into());
        let at = on_datum(&mut app, "Mid");
        assert_eq!(viewport::menu_target(&mut app, at), Some(mid.clone()));
        let journal = app.session.journal.len();
        apply(&mut app, mid.clone(), Action::Hide);
        assert!(!app.session.shows(ItemKind::Datum, "Mid") && app.session.is_dirty());
        assert_eq!(app.session.journal.len(), journal);
        assert_ne!(viewport::menu_target(&mut app, at), Some(mid.clone()), "a hidden datum is not picked");
        apply(&mut app, mid.clone(), Action::Show);
        assert!(app.session.shows(ItemKind::Datum, "Mid"));

        // A hidden body is neither drawn nor picked.
        let cell = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        let centre = app.session.design.as_ref().unwrap().bodies[0].measure().unwrap().centroid;
        let top = viewport::to_screen(&app, crate::results::tests::mm([centre[0], centre[1], 10.0])).unwrap();
        assert!(app.pick_at(top).is_some());
        apply(&mut app, Target::Body(cell.clone()), Action::Isolate);
        assert!(app.session.shows(ItemKind::Body, &cell) && !app.session.shows(ItemKind::Datum, "P"));
        apply(&mut app, Target::Body(cell.clone()), Action::Hide);
        app.display();
        assert!(app.pick.names.iter().all(|n| n.name != cell));
        assert!(app.pick_at(top).is_none_or(|i| !i.describe().contains(cell.as_str())));
        apply(&mut app, Target::Body(cell), Action::ShowAll);
        assert!(app.session.view.is_empty());

        // Edit… opens the datum's edit form filled in; running it is the edit command.
        apply(&mut app, Target::Def(Def::Datum, "P".into()), Action::Edit);
        let d = app.dialog.as_mut().unwrap();
        assert_eq!(d.command, "geometry.datum.point.edit");
        assert!(d.text.contains("[0.0,0.0,0.0]"), "{}", d.text);
        d.text = json!({"name": "P", "by": {"type": "coordinates", "point": [1, 0, 0]}}).to_string();
        app.run_dialog().unwrap();
        assert_eq!(app.session.journal.last().map(|(c, _)| c.as_str()), Some("geometry.datum.point.edit"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn deleting_one_of_two_hex_mesh_rows_preserves_shared_nodes_and_undo_restores_the_solve() {
        let pair = fieldcraft_geometry::sample::step_assembly(2.0).unwrap();
        let (design, _) = fieldcraft_geometry::open_geometry("Pair.step", &pair).unwrap();
        let [left, right] = design.bodies.as_slice() else { panic!("expected two adjacent blocks") };
        let (left, right) = (left.name.clone(), right.name.clone());
        let mut session = Session::default();
        session.design = Some(design.into());
        let mut app = ModelApp::new(session);
        app.run("mesh.hex.blocks", json!({"size": 1.0})).unwrap();
        app.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "Pair", "geometry": [{"body": left},{"body": right}]}},
            {"command": "model.set.create", "params": {"name": "Support", "geometry": [{"body": left}]}},
            {"command": "model.set.create", "params": {"name": "Loaded", "geometry": [{"body": right}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "Solid", "kind": {"type": "solid"}, "material": "Steel", "set": "Pair"}},
            {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "Support"}}},
            {"command": "model.load.create", "params": {"name": "Pull", "type": "force", "target": {"set": "Loaded"}, "vector": [1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Tension", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}}
        ])).unwrap();
        let kept = app.session.model.resolve_set("Support").unwrap();
        let removed = app.session.model.resolve_set("Loaded").unwrap();
        let shared = kept.nodes.iter().find(|n| removed.nodes.contains(n)).expect("the blocks share nodes");
        app.run("model.set.create", json!({"name": "Interface", "nodes": [shared]})).unwrap();
        app.run("model.set.create", json!({"name": "Inspection", "elements": [removed.elements[0]]})).unwrap();
        app.run("solve.static", json!({"step": "Tension"})).unwrap();
        let before = app.session.model.clone();

        app.tree_open.insert("geometry".into());
        let ctx = egui::Context::default();
        let labels = |app: &mut ModelApp| hover_frame(app, &ctx, Vec::new()).1.into_iter().map(|(label, _)| label).collect::<Vec<_>>();
        let left_mesh = format!("hex8 · {left}");
        let right_mesh = format!("hex8 · {right}");
        hovers_drawn(&mut app, &ctx, &[("browser", &right_mesh, egui::PointerButton::Secondary)]);
        let (_, menu) = hover_frame(&mut app, &ctx, Vec::new());
        assert!(menu.iter().any(|(label, _)| label == &left_mesh));
        let at = menu.iter().find(|(label, _)| label == "Delete Mesh").expect("mesh row offers Delete Mesh").1;
        for events in click(at, egui::PointerButton::Primary) {
            hover_frame(&mut app, &ctx, events);
        }
        assert_eq!(app.session.journal.last(), Some(&("mesh.clear".into(), json!({"bodies": [right]}))));
        assert_eq!(app.display().meshed, [true, false], "the viewport still draws both CAD bodies");
        let model = &app.session.model;
        assert_eq!(model.nodes().keys().copied().collect::<Vec<_>>(), kept.nodes);
        assert_eq!(model.elements().keys().copied().collect::<Vec<_>>(), kept.elements);
        assert!(kept.elements.iter().all(|e| model.element(*e) == before.element(*e)));
        let report = app.reply.as_ref().unwrap();
        assert!(!report.can_rerun);
        assert_eq!(report.value["stale_sets"], json!(["Inspection"]));
        assert_eq!(report.value["results_cleared"], json!(["Tension"]));
        assert!(app.session.result("Tension").is_none());
        // Bodies show under their open part rows.
        for n in crate::browser::parts_of(&app).nodes {
            if matches!(n.kind, crate::parts::Kind::Part | crate::parts::Kind::Instance) && n.folds {
                app.tree_open.insert(n.key);
            }
        }
        let remaining = labels(&mut app);
        assert!(remaining.contains(&left_mesh) && !remaining.contains(&right_mesh));
        assert!(remaining.contains(&left) && remaining.contains(&right), "both CAD rows remain");

        app.run("edit.undo", json!({})).unwrap();
        assert_eq!(app.session.model, before);
        assert!(app.session.result("Tension").is_some());
        assert!(labels(&mut app).contains(&right_mesh));
        app.run("edit.redo", json!({})).unwrap();
        app.run("mesh.tet.generate", json!({"body": right, "size": 1.0})).unwrap();
        assert!(labels(&mut app).contains(&format!("tet4 · {right}")));
        assert_eq!(app.display().meshed, [true, true]);
        assert_eq!(app.session.model.body_elements(&left), kept.elements);

        app.open_form("mesh.clear", json!({"bodies": [right]}));
        app.run_dialog().unwrap();
        assert!(!app.reply.as_ref().unwrap().can_rerun, "a Clear Mesh reply offers no Run again");
    }

    /// A seed is selected, described, edited and deleted from the browser like a definition
    /// (#352).
    #[test]
    fn seeds_are_selected_edited_and_deleted() {
        let (mut app, dir) = plate();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let edge = json!({"body": bodies[0]["name"], "edge": bodies[0]["edges"][0]["name"]});
        app.run("mesh.seed.edge", json!({"edges": [edge], "count": 6, "bias": {"ratio": 4, "toward": "end"}})).unwrap();
        let seed = app.session.model.seeds()[0].clone();
        app.select_seed(seed.on.clone());
        assert!(app.selected.is_none() && crate::context::has_context(&mut app));
        assert_eq!(app.pick.selection.len(), 1, "its edge is picked");
        let rows = crate::describe::seed_rows(&seed, app.session.units());
        let text: Vec<String> = rows.iter().map(|(k, v)| format!("{k}: {v}")).collect();
        assert!(text.iter().any(|r| r.contains('6')) && text.iter().any(|r| r.contains('4')), "{text:?}");
        assert!(!text.iter().any(|r| r.contains('{')), "{text:?}");
        apply(&mut app, Target::Seed(seed.on.clone()), Action::Edit);
        let d = app.dialog.as_ref().unwrap();
        assert_eq!(d.command, "mesh.seed.edge");
        let params: Value = serde_json::from_str(&d.text).unwrap();
        assert_eq!((params["count"].clone(), params["edges"][0]["body"].clone()), (json!(6), bodies[0]["name"].clone()), "{params}");
        app.close_dialog();
        apply(&mut app, Target::Seed(seed.on.clone()), Action::Delete);
        assert!(app.session.model.seeds().is_empty());
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(Default::default(), |ui| app.logic(ui.ctx()));
        out.textures_delta.clear();
        assert!(app.selected_seed.is_none(), "a deleted seed is no longer selected");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A face seed is described, edited with Seed Faces and deleted like an edge seed.
    #[test]
    fn face_seeds_are_edited_and_deleted_with_their_own_command() {
        let (mut app, dir) = plate();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let face = json!({"body": bodies[0]["name"], "face": bodies[0]["faces"][0]["name"]});
        app.run("mesh.seed.face", json!({"faces": [face], "size": 2.5, "bias": {"ratio": 3, "toward": "both"}})).unwrap();
        let seed = app.session.model.seeds()[0].clone();
        assert!(seed.on_face());
        let rows = crate::describe::seed_rows(&seed, app.session.units());
        assert_eq!(rows[0].0, "Face", "{rows:?}");
        apply(&mut app, Target::Seed(seed.on.clone()), Action::Edit);
        let d = app.dialog.as_ref().unwrap();
        assert_eq!(d.command, "mesh.seed.face");
        let params: Value = serde_json::from_str(&d.text).unwrap();
        assert_eq!((params["faces"][0].clone(), params["bias"]["toward"].clone()), (face, json!("both")), "{params}");
        app.close_dialog();
        apply(&mut app, Target::Seed(seed.on.clone()), Action::Delete);
        assert!(app.session.model.seeds().is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A load in use is not deleted, but its prompt offers the way there: deactivate it in the
    /// steps that use it, after which the same prompt deletes it (A4-10).
    #[test]
    fn a_load_in_use_is_deactivated_then_deleted() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let (load, step) = ("Push", "Load");
        app.ask_delete(Def::Load, load);
        let Some(crate::files::Prompt::Delete(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert!(!ask.allowed() && ask.steps == [step], "{ask:?}");
        assert_eq!(ask.deactivate_label().as_deref(), Some("Deactivate in step Load"));
        app.answer_deactivate();
        assert!(app.session.model.steps().iter().all(|s| !s.loads.contains(load)));
        let Some(crate::files::Prompt::Delete(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert!(ask.allowed() && ask.steps.is_empty(), "{ask:?}");
        app.answer_delete(true);
        assert!(!app.session.model.loads().contains_key(load));
    }

    /// Several selected definitions are deleted in one go, each after those that use it; one that
    /// something else uses refuses them all, naming what (#1928).
    #[test]
    fn several_are_deleted_users_first_or_refused_together() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let of = |app: &ModelApp, kind: Def| kind.names(&app.session.model).into_iter().map(move |n| (kind, n)).collect::<Vec<_>>();
        let (materials, sections, steps) = (of(&app, Def::Material), of(&app, Def::Section), of(&app, Def::Step));
        assert!(!materials.is_empty() && !sections.is_empty() && !steps.is_empty());
        let before = app.session.model.clone();
        // The material alone is used by its section.
        app.select_definitions(materials.iter().chain(&steps).cloned().collect());
        let target = Target::Def(Def::Material, materials[0].1.clone());
        let menu = items(&app, &target);
        assert!(menu.len() == 1 && menu[0].id == "delete", "the menu acts on them all");
        apply(&mut app, target, Action::Delete);
        let Some(crate::files::Prompt::DeleteMany(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert!(!ask.allowed() && ask.question().contains(&sections[0].1), "{}", ask.question());
        app.answer_delete_many(true);
        assert_eq!(app.session.model, before, "nothing is deleted");
        // With the section selected too, all of them go, the section before its material.
        let all: Vec<_> = materials.iter().chain(&sections).chain(&steps).cloned().collect();
        app.ask_delete_many(all.clone());
        let Some(crate::files::Prompt::DeleteMany(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        let at = |item: &(Def, String)| ask.items.iter().position(|x| x == item).unwrap();
        assert!(ask.allowed() && ask.items.len() == all.len() && at(&sections[0]) < at(&materials[0]), "{ask:?}");
        app.answer_delete_many(false);
        assert_eq!(app.session.model, before, "Cancel deletes nothing");
        app.ask_delete_many(all.clone());
        app.answer_delete_many(true);
        assert!(all.iter().all(|(k, n)| !k.exists(&app.session.model, n)), "{:?}", app.status);
        for _ in &all {
            app.run("edit.undo", json!({})).unwrap();
        }
        assert_eq!(app.session.model, before, "undo brings them back");
    }

    /// Delete… on every item the browser lists runs its kind's delete command once confirmed,
    /// and the item is gone: point masses, springs, size controls (mesh.size.clear), face
    /// merges and absorbs, splits, stitches, defeatures, midsurfaces; a saved view and a render (view state,
    /// asked first too); a rigid wall at once, by its index (#A1-01–03, #A1-05, #A1-08).
    #[test]
    fn delete_on_each_kind_runs_its_delete_command() {
        let mut app = crate::browser::tests::every_kind();
        // The render first: the view it starts from is refused while it stands.
        apply(&mut app, Target::View("Front".into()), Action::Delete);
        let Some(crate::files::Prompt::Delete(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert!(!ask.allowed() && ask.users == ["render `Clip`"], "{ask:?}");
        app.answer_delete(true);
        assert!(app.session.view.saved("Front").is_some());
        let new = [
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
        ];
        let mut targets: Vec<Target> =
            crate::browser::tests::listed(&app).into_iter().filter(|t| !matches!(t, Target::Def(k, _) if !new.contains(k))).collect();
        // The render before the view it starts from.
        targets.sort_by_key(|t| matches!(t, Target::View(_)));
        assert_eq!(targets.len(), 16, "{targets:?}");
        for target in targets {
            let before = app.session.journal.len();
            let deleted = match &target {
                Target::Def(kind, name) => {
                    apply(&mut app, target.clone(), Action::Delete);
                    app.answer_delete(true);
                    let journal = app.session.journal.last().map(|(c, _)| c.clone());
                    assert_eq!(journal, Some(kind.command("delete")), "{target:?}: {:?}", app.status);
                    !kind.exists(&app.session.model, name)
                }
                Target::View(_) | Target::Render(_) => {
                    apply(&mut app, target.clone(), Action::Delete);
                    app.answer_delete(true);
                    assert_eq!(app.session.journal.len(), before, "view state is not journalled");
                    !crate::browser::tests::listed(&app).contains(&target)
                }
                Target::RigidWall { .. } => {
                    apply(&mut app, target.clone(), Action::Delete);
                    assert_eq!(app.session.journal.last().map(|(c, _)| c.as_str()), Some("interaction.rigid_wall.delete"));
                    !crate::browser::tests::listed(&app).contains(&target)
                }
                Target::Body(_)
                | Target::Mesh(_)
                | Target::Surface(_)
                | Target::Seed(_)
                | Target::GlobalSize
                | Target::SubGeometry(_)
                | Target::MeshEntity(..)
                | Target::MultiSelection { .. }
                | Target::ViewportBackground
                | Target::Part { .. } => continue,
            };
            assert!(deleted, "{target:?} is gone: {:?}", app.status);
        }
    }

    /// Edit… opens each editable kind's form filled in, and running it unchanged changes
    /// nothing; merges, splits and stitches are not editable (made again instead); Restore shows
    /// a saved view; a rigid wall opens interaction.rigid_wall.edit (#A1-05, #A1-08).
    #[test]
    fn edit_and_restore_on_the_new_kinds() {
        let mut app = crate::browser::tests::every_kind();
        for (kind, name, command) in [
            (Def::Mass, "motor", "model.mass.edit"),
            (Def::Spring, "mount", "model.spring.edit"),
            (Def::Connector, "pin", "model.connector.edit"),
            (Def::SizeControl, "Fine", "mesh.size.set"),
        ] {
            let before = definition_of(&app, kind, name);
            apply(&mut app, Target::Def(kind, name.into()), Action::Edit);
            assert_eq!(app.dialog.as_ref().map(|d| d.command), Some(command), "{kind:?}");
            app.run_dialog().unwrap();
            assert_eq!(definition_of(&app, kind, name), before, "{kind:?}");
        }
        apply(&mut app, Target::Def(Def::Defeature, "Small".into()), Action::Edit);
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("geometry.defeature"));
        app.close_dialog();
        // Its length in the form's units (the impact sample is in millimetres), its walls as rows.
        apply(&mut app, Target::Def(Def::Midsurface, "Thin".into()), Action::Edit);
        let d = app.dialog.as_ref().unwrap();
        let params: Value = serde_json::from_str(&d.text).unwrap();
        assert_eq!((d.command, params["max_thickness"].as_f64()), ("geometry.midsurface", Some(4.0)), "{params}");
        assert_eq!(params["walls"], json!([{"a": "F1:+z", "b": "F1:-z"}]), "{params}");
        app.close_dialog();
        // A mesh plan and a relaxation field are applied, not edited; an initial field is mapped
        // again under its name.
        for (kind, name, command, key) in
            [(Def::MeshPlan, "Plan-Base", "mesh.plan.apply", "plan"), (Def::Relaxation, "Relax1", "mesh.node.relax.apply", "field")]
        {
            apply(&mut app, Target::Def(kind, name.into()), Action::Apply);
            let d = app.dialog.as_ref().unwrap();
            let params: Value = serde_json::from_str(&d.text).unwrap();
            assert_eq!((d.command, params[key].as_str()), (command, Some(name)), "{kind:?}");
            app.close_dialog();
        }
        for (kind, name) in [
            (Def::FaceMerge, "Fillet"),
            (Def::FaceSplit, "Band"),
            (Def::Stitch, "Gaps"),
            (Def::InitialField, "Warm"),
            (Def::MeshPlan, "Plan-Base"),
            (Def::Relaxation, "Relax1"),
        ] {
            assert!(kind.edit_command(&app.session.model, name).is_none() && kind.rename_kind().is_none(), "{kind:?}");
        }
        assert_eq!(
            (Def::Mass.rename_kind(), Def::Spring.rename_kind(), Def::Connector.rename_kind()),
            (Some("point_mass"), Some("spring"), Some("connector"))
        );
        apply(&mut app, Target::Render("Clip".into()), Action::Edit);
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("results.render.save"));
        app.close_dialog();
        // A rigid wall opens its own edit, filled in; running it unchanged changes nothing.
        let wall = |app: &ModelApp| match &app.session.model.step("Impact").map(|s| &s.procedure) {
            Some(fieldcraft_model::Procedure::ExplicitDynamic(e)) => e.rigid_walls.first().cloned(),
            _ => None,
        };
        let before = wall(&app);
        apply(&mut app, Target::RigidWall { step: "Impact".into(), index: 0 }, Action::Edit);
        let d = app.dialog.as_ref().unwrap();
        let params: Value = serde_json::from_str(&d.text).unwrap();
        assert_eq!(
            (d.command, params["step"].as_str(), params["index"].as_u64()),
            ("interaction.rigid_wall.edit", Some("Impact"), Some(0)),
            "{params}"
        );
        app.run_dialog().unwrap();
        assert!(app.dialog.is_none() && before.is_some() && wall(&app) == before);
        app.session.view.current = None;
        apply(&mut app, Target::View("Front".into()), Action::Restore);
        assert_eq!(app.session.view.current.as_deref(), Some("Front"), "{:?}", app.status);
    }

    /// #1167: a nonlinear static step whose loads have their own load paths opens in its form
    /// with them, the form checks each load's path (a malformed one is named by its load), and
    /// running it unchanged keeps them. Before, the form had no `load_paths` field: it could not
    /// show, create or check them.
    #[test]
    fn a_nonlinear_step_with_load_paths_is_edited_and_kept() {
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        let paths = json!({"Push": [[0.0, 0.0], [0.5, 1.0], [1.0, 0.25]]});
        app.run(
            "model.step.create",
            json!({"name": "Cycle", "procedure": {"type": "nonlinear_static", "load_paths": paths}, "boundary_conditions": ["Clamp"], "loads": ["Push"]}),
        )
        .unwrap();
        let before = definition_of(&app, Def::Step, "Cycle");
        assert_eq!(before.as_ref().map(|d| d["procedure"]["load_paths"].clone()), Some(paths.clone()), "{before:?}");
        apply(&mut app, Target::Def(Def::Step, "Cycle".into()), Action::Edit);
        let d = app.dialog.as_ref().unwrap();
        let params: Value = serde_json::from_str(&d.text).unwrap();
        assert_eq!(params["procedure"]["load_paths"], paths, "{params}");
        let form = fieldcraft_engine::find_command(d.command).and_then(|s| s.form).unwrap();
        assert!(fieldcraft_engine::schema::problems(form, &params).is_empty(), "{params}");
        let mut bad = params.clone();
        bad["procedure"]["load_paths"]["Push"] = json!([[0.0, 1.0, 2.0]]);
        let problems = fieldcraft_engine::schema::problems(form, &bad);
        assert!(problems.iter().any(|p| p.path == "procedure/load_paths/Push"), "{problems:?}");
        // One entry per load, at most MAX_LOAD_PATHS of them.
        let mut many = params.clone();
        let paths: serde_json::Map<String, Value> =
            (0..=fieldcraft_model::MAX_LOAD_PATHS).map(|i| (format!("L{i}"), json!([[0.0, 0.0], [1.0, 1.0]]))).collect();
        many["procedure"]["load_paths"] = Value::Object(paths);
        let problems = fieldcraft_engine::schema::problems(form, &many);
        assert!(
            problems.iter().any(|p| p.path == "procedure/load_paths"
                && p.kind == fieldcraft_engine::schema::ProblemKind::TooManyEntries { max: fieldcraft_model::MAX_LOAD_PATHS }),
            "{problems:?}"
        );
        app.run_dialog().unwrap();
        assert_eq!(definition_of(&app, Def::Step, "Cycle"), before);
    }

    fn definition_of(app: &ModelApp, kind: Def, name: &str) -> Option<Value> {
        crate::browser::definition(&app.session.model, kind, name)
    }

    /// Delete asks first: a datum a partition uses names it and deletes both on confirmation;
    /// a definition in use elsewhere is refused.
    #[test]
    fn deleting_lists_what_uses_it_and_cascades_or_refuses() {
        let (mut app, dir) = plate();
        apply(&mut app, Target::Def(Def::Datum, "Mid".into()), Action::Delete);
        let Some(crate::files::Prompt::Delete(ask)) = app.prompt.clone() else { panic!("{:?}", app.prompt) };
        assert_eq!(ask.users, ["partition `Half`"]);
        assert!(ask.allowed() && ask.question().contains("partition `Half`"));
        // Cancel changes nothing; Delete deletes the datum and its partition in one step.
        app.answer_delete(false);
        assert!(app.prompt.is_none() && app.session.model.datum("Mid").is_some());
        app.selected = Some((Def::Datum, "Mid".into()));
        app.ask_delete(Def::Datum, "Mid");
        app.answer_delete(true);
        assert_eq!(app.session.journal.last(), Some(&("geometry.datum.delete".to_string(), json!({"name": "Mid", "cascade": true}))));
        assert!(app.session.model.partitions().is_empty() && app.selected.is_none());

        // A material a section uses is refused: no Delete.
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.ask_delete(Def::Material, "Steel");
        let Some(crate::files::Prompt::Delete(ask)) = app.prompt.clone() else { panic!() };
        assert!(!ask.allowed() && !ask.users.is_empty());
        let journal = app.session.journal.len();
        app.answer_delete(true);
        assert!(app.session.model.materials().contains_key("Steel"));
        assert_eq!(app.session.journal.len(), journal);
        // Active in step switches a boundary condition per step.
        let bc = app.session.model.boundary_conditions().keys().next().unwrap().clone();
        let step = app.session.model.steps()[0].name.clone();
        apply(&mut app, Target::Def(Def::BoundaryCondition, bc.clone()), Action::Active { step: step.clone(), active: false });
        assert!(!app.session.model.step(&step).unwrap().boundary_conditions.contains(&bc));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The form open now: its command and parameters.
    fn open_form_of(app: &ModelApp) -> (String, Value) {
        let d = app.dialog.as_ref().expect("a form is open");
        (d.command.to_string(), serde_json::from_str(&d.text).unwrap())
    }

    /// Submit the open form as OK does: its command with its parameters.
    fn submit(app: &mut ModelApp) -> Value {
        let (command, params) = open_form_of(app);
        let pending = app.dialog.as_ref().and_then(|d| d.pending_set.clone());
        if let Some(set) = pending {
            app.run("model.set.create", set).unwrap();
        }
        app.close_dialog();
        app.run(&command, params).unwrap_or_else(|e| panic!("{command}: {e}"))
    }

    fn face_of(app: &mut ModelApp) -> (String, GeometryRef) {
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let body = bodies[0]["name"].as_str().unwrap().to_string();
        let face = |f: &Value| GeometryRef { body: body.clone(), entity: Entity::Face(f["name"].as_str().unwrap().into()) };
        (body.clone(), face(&bodies[0]["faces"][0]))
    }

    /// Delete Node is offered only for a node no element uses (the command refuses the others);
    /// Delete Node and Delete Element send the label their commands take.
    #[test]
    fn deleting_a_mesh_entity_sends_its_label() {
        let mut app = crate::browser::tests::every_kind();
        app.run("mesh.node.add", json!({"label": 900_000, "xyz": [0, 0, 0]})).unwrap();
        let has_delete = |app: &ModelApp, t: &Target| items(app, t).iter().any(|i| picked(i) == Some(Action::Delete));
        let used = *app.session.model.elements().values().next().and_then(|e| e.nodes.first()).unwrap();
        let (orphan, used) = (Target::from_item(&Item::Node(900_000), &app.session.model), Target::from_item(&Item::Node(used), &app.session.model));
        assert!(matches!(orphan, Target::MeshEntity(_, true)) && has_delete(&app, &orphan));
        assert!(matches!(used, Target::MeshEntity(_, false)) && !has_delete(&app, &used), "a node an element uses cannot be removed");
        apply(&mut app, orphan, Action::Delete);
        assert_eq!(app.session.journal.last(), Some(&("mesh.node.remove".into(), json!({"label": 900_000}))));
        assert!(app.session.model.node(900_000).is_none());
        let element = *app.session.model.elements().keys().next().unwrap();
        apply(&mut app, Target::MeshEntity(Item::Element(element), true), Action::Delete);
        assert_eq!(app.session.journal.last(), Some(&("mesh.element.remove".into(), json!({"label": element}))));
        assert!(app.session.model.element(element).is_none());
        let next = *app.session.model.elements().keys().next().unwrap();
        let face = Item::Face(fieldcraft_model::ElementFace { element: next, face: 1 });
        apply(&mut app, Target::MeshEntity(face, true), Action::Delete);
        assert_eq!(app.session.journal.last(), Some(&("mesh.element.remove".into(), json!({"label": next}))));
    }

    /// The relative error of a value shown in a display unit and read back: dividing by the unit's
    /// factor and multiplying by it each round once (half an epsilon each), so 2 epsilons bound
    /// it; a conversion applied twice would be off by the factor itself.
    const ROUND_TRIP: f64 = 2.0 * f64::EPSILON;

    /// Equal JSON, numbers to [`ROUND_TRIP`].
    fn same_json(a: &Option<Value>, b: &Option<Value>) -> bool {
        fn same(a: &Value, b: &Value) -> bool {
            match (a, b) {
                (Value::Number(x), Value::Number(y)) => match (x.as_f64(), y.as_f64()) {
                    (Some(x), Some(y)) => (x - y).abs() <= ROUND_TRIP * x.abs().max(y.abs()),
                    _ => x == y,
                },
                (Value::Array(x), Value::Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(x, y)| same(x, y)),
                (Value::Object(x), Value::Object(y)) => x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| same(v, w))),
                _ => a == b,
            }
        }
        match (a, b) {
            (Some(a), Some(b)) => same(a, b),
            _ => a == b,
        }
    }

    /// Duplicate opens the create form of each kind that offers it; submitting it makes a copy
    /// that equals the original, in every unit system (the form is not converted twice).
    #[test]
    fn duplicate_makes_an_equal_copy_in_any_unit_system() {
        for system in ["default", "in-lbf-s-psi"] {
            let mut app = crate::browser::tests::every_kind();
            app.run("model.units", json!({"system": system})).unwrap();
            let mut made = 0;
            for target in crate::browser::tests::listed(&app) {
                let Target::Def(def, name) = target else { continue };
                let offered = items(&app, &Target::Def(def, name.clone())).iter().any(|i| picked(i) == Some(Action::Duplicate));
                assert_eq!(offered, duplicable(def) && def.edit(&app.session.model, &name, app.session.units()).is_some(), "{def:?}");
                if !offered {
                    continue;
                }
                apply(&mut app, Target::Def(def, name.clone()), Action::Duplicate);
                let (command, params) = open_form_of(&app);
                assert_eq!(command, duplicate_form(&app, def, &name).unwrap().0);
                let copy = params["name"].as_str().unwrap().to_string();
                submit(&mut app);
                assert_eq!(app.session.journal.last().map(|(c, _)| c.as_str()), Some(command.as_str()));
                let without_name = |mut v: Option<Value>| {
                    if let Some(o) = v.as_mut().and_then(Value::as_object_mut) {
                        o.remove("name");
                    }
                    v
                };
                let (a, b) = (without_name(definition_of(&app, def, &copy)), without_name(definition_of(&app, def, &name)));
                assert!(same_json(&a, &b), "{system} {def:?} {name}: {a:?} vs {b:?}");
                made += 1;
            }
            assert!(made >= 8, "{system}: {made} kinds duplicated");
        }
    }

    /// A face has no Hide, Isolate or Delete (the view hides bodies, and a face is no definition),
    /// and Hide on a body hides it.
    #[test]
    fn a_face_offers_no_hide_isolate_or_delete() {
        let (mut app, dir) = plate();
        let (body, face) = face_of(&mut app);
        let ids = |app: &ModelApp, t: &Target| items(app, t).into_iter().map(|i| i.id).collect::<Vec<_>>();
        let on_face = ids(&app, &Target::SubGeometry(face));
        assert!(["hide", "show", "isolate", "delete"].iter().all(|id| !on_face.contains(&id.to_string())), "{on_face:?}");
        let on_body = ids(&app, &Target::Body(body.clone()));
        assert!(on_body.contains(&"hide".to_string()), "{on_body:?}");
        apply(&mut app, Target::Body(body.clone()), Action::Hide);
        assert!(!app.session.shows(ItemKind::Body, &body));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// #1177: a meshed body's menu offers Wireframe, which draws its mesh as edges only while the
    /// other bodies stay shaded, then Shaded, which brings its faces back; a body without a mesh
    /// offers neither.
    #[test]
    fn a_meshed_body_is_drawn_as_wireframe_from_its_menu() {
        let (mut app, dir) = plate();
        let bodies: Vec<String> = app.session.design.as_ref().unwrap().bodies.iter().map(|b| b.name.clone()).collect();
        let (meshed, bare) = (bodies[0].clone(), bodies[1].clone());
        app.run("mesh.tet.generate", json!({"body": meshed, "size": 10})).unwrap();
        let ids = |app: &ModelApp, b: &str| items(app, &Target::Body(b.to_string())).into_iter().map(|i| i.id).collect::<Vec<_>>();
        assert!(ids(&app, &meshed).contains(&"wireframe".to_string()), "{:?}", ids(&app, &meshed));
        assert!(!ids(&app, &bare).iter().any(|i| i == "wireframe" || i == "shaded"), "{:?}", ids(&app, &bare));
        let faces = app.display().tris.len();
        assert!(faces > 0);
        apply(&mut app, Target::Body(meshed.clone()), Action::Wireframe(true));
        assert!(app.session.wireframe.contains(&meshed));
        assert!(app.display().tris.iter().all(|t| t.wire) && app.display().edges.iter().all(|e| e.wire));
        assert!(ids(&app, &meshed).contains(&"shaded".to_string()));
        apply(&mut app, Target::Body(meshed.clone()), Action::Wireframe(false));
        assert!(app.session.wireframe.is_empty() && app.display().tris.len() == faces);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A stale set is offered a rebuild: its form opens without the dead labels and with the
    /// geometry it had, and OK clears the mark. A set that is not stale is not offered it (#1599).
    #[test]
    fn a_stale_set_is_rebuilt_from_geometry() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run("model.set.create", json!({"name": "Picked", "nodes": [1, 2]})).unwrap();
        let target = Target::Def(Def::Set, "Picked".into());
        let offered = |app: &ModelApp| items(app, &target).iter().any(|i| i.id == "rebuild_set");
        assert!(!offered(&app));
        app.session.model.mark_sets_stale(&["Picked".to_string()], "a remesh replaced the mesh they were on");
        assert!(offered(&app));
        assert!(duplicate_form(&app, Def::Set, "Picked").is_none(), "a copy would lose the mark");
        assert!(!items(&app, &target).iter().any(|i| i.id == "duplicate"));
        app.select([crate::selection::Item::Node(1)], Mode::Replace);
        apply(&mut app, target.clone(), Action::RebuildSet);
        crate::set_form::sync(&mut app);
        let (command, params) = open_form_of(&app);
        assert_eq!((command.as_str(), &params["name"]), ("model.set.edit", &json!("Picked")));
        assert!(params.get("nodes").is_none_or(|n| n.is_null() || n == &json!([])), "{params}");
        app.select([crate::selection::Item::Node(1)], Mode::Replace);
        assert_eq!(crate::set_form::waits(&app), Some("Pick the faces, edges or bodies the set is on"), "labels alone go stale again");
        app.close_dialog();
        assert!(app.session.model.set("Picked").is_some_and(|s| s.stale.is_some()), "Cancel changes nothing");
    }

    /// Rebuild keeps the set's geometry and drops its labels, and OK clears the mark.
    #[test]
    fn rebuilding_a_stale_set_keeps_its_geometry_and_clears_the_mark() {
        let (mut app, dir) = plate();
        let (_, face) = face_of(&mut app);
        app.run("model.set.create", json!({"name": "Picked", "geometry": [face]})).unwrap();
        let mut set = app.session.model.set("Picked").unwrap().clone();
        set.nodes = [1].into_iter().collect();
        app.session.model.replace_set("Picked", set).unwrap();
        app.session.model.mark_sets_stale(&["Picked".to_string()], "a remesh replaced the mesh they were on");
        apply(&mut app, Target::Def(Def::Set, "Picked".into()), Action::RebuildSet);
        crate::set_form::sync(&mut app);
        assert_eq!(open_form_of(&app).1["geometry"], json!([face]));
        submit(&mut app);
        let set = app.session.model.set("Picked").unwrap();
        assert!(set.stale.is_none() && set.nodes.is_empty() && set.geometry.len() == 1, "{set:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Create Set from a body, a face and a node opens the set form with that member, and the set
    /// is made.
    #[test]
    fn create_set_takes_the_clicked_entity() {
        let (mut app, dir) = plate();
        let (body, face) = face_of(&mut app);
        for (target, key) in [(Target::Body(body.clone()), "geometry"), (Target::SubGeometry(face), "geometry")] {
            apply(&mut app, target, Action::CreateSet);
            let (command, params) = open_form_of(&app);
            assert_eq!(command, "model.set.create");
            assert_eq!(params[key][0]["body"], json!(body), "{params}");
            submit(&mut app);
        }
        assert_eq!(app.session.model.sets().len(), 2);
        let _ = std::fs::remove_dir_all(&dir);
        let mut app = crate::browser::tests::every_kind();
        let node = *app.session.model.nodes().keys().next().unwrap();
        apply(&mut app, Target::MeshEntity(Item::Node(node), true), Action::CreateSet);
        assert_eq!(open_form_of(&app).1["nodes"], json!([node]));
        submit(&mut app);
    }

    /// A part row's menu lists the part's entries (Position and Pattern greyed, planned), and Make
    /// a set from it makes the set of the part's bodies.
    #[test]
    fn a_part_rows_menu_acts_on_its_bodies() {
        let (mut app, dir) = plate();
        let body = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        let place = |id: &str, name: &str, component: &str, parent: Option<&str>, bodies: Vec<String>| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: name.into(),
            path: String::new(),
            component: component.into(),
            parent: parent.map(str::to_string),
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            bodies,
            visible: true,
            suppressed: false,
        };
        let rig = vec![place("1", "Rig:1", "Rig", None, Vec::new()), place("1/2", "Plate:1", "Plate", Some("1"), vec![body.clone()])];
        app.session.model.set_instances(rig).unwrap();
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}})).unwrap();
        app.tree_open.insert("geometry".into());
        let ctx = egui::Context::default();
        hovers_drawn(&mut app, &ctx, &[("browser", "Plate", egui::PointerButton::Secondary)]);
        let (_, menu) = hover_frame(&mut app, &ctx, Vec::new());
        let labels: Vec<&str> = menu.iter().map(|(l, _)| l.as_str()).collect();
        for entry in ["Hide", "Isolate", "Mesh this part", "Section…", "Make a set from it", "Select all instances", "Position…", "Pattern…"] {
            assert!(labels.contains(&entry), "{entry} in {labels:?}");
        }
        let target = Target::Part { label: "Plate".into(), bodies: vec![body.clone()], component: Some("Plate".into()), instance: None };
        let entries = items(&app, &target);
        assert!(entries.iter().filter(|i| i.id.starts_with("assembly.instance.")).all(|i| !i.enabled));
        let at = menu.iter().find(|(l, _)| l == "Make a set from it").unwrap().1;
        for events in click(at, egui::PointerButton::Primary) {
            hover_frame(&mut app, &ctx, events);
        }
        let (command, params) = open_form_of(&app);
        assert_eq!(command, "model.set.create");
        assert_eq!(params["geometry"], json!([{"body": body}]), "{params}");
        submit(&mut app);
        let sets = app.session.model.sets();
        assert!(sets.values().any(|s| s.geometry == [GeometryRef::body(body.as_str()).unwrap()]), "{sets:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Mesh this part on a two-body part opens the mesher's form with both bodies, and Zoom to
    /// part frames one body: the camera's target moves to it.
    #[test]
    fn mesh_this_part_takes_every_body_and_zoom_frames_the_part() {
        let (mut app, dir) = plate();
        let bodies: Vec<String> = app.session.design.as_ref().unwrap().bodies.iter().map(|b| b.name.clone()).collect();
        assert_eq!(bodies.len(), 2, "the partition halves the plate");
        let part = Target::Part { label: "Plate".into(), bodies: bodies.clone(), component: None, instance: None };
        assert!(items(&app, &part).iter().any(|i| picked(i) == Some(Action::MeshPart)));
        apply(&mut app, part, Action::MeshPart);
        let (command, params) = open_form_of(&app);
        assert_eq!(command, "mesh.tet.generate");
        assert_eq!(params["bodies"], json!(bodies), "{params}");

        app.fit_view();
        let before = app.cam.target;
        let half = Target::Part { label: "Half".into(), bodies: vec![bodies[1].clone()], component: None, instance: None };
        let fit = items(&app, &half).into_iter().find(|i| picked(i) == Some(Action::FitPart)).unwrap();
        assert_eq!(fit.shortcut, "F");
        apply(&mut app, half, Action::FitPart);
        assert_ne!(app.cam.target, before, "the view frames the half");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Rename on an instance row opens the instance rename form on that instance, on a part row
    /// on its component.
    #[test]
    fn rename_opens_the_instance_or_component_form() {
        let mut app = ModelApp::new(Session::default());
        let place = |id: &str, name: &str, component: &str, parent: Option<&str>| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: name.into(),
            path: String::new(),
            component: component.into(),
            parent: parent.map(str::to_string),
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            bodies: Vec::new(),
            visible: true,
            suppressed: false,
        };
        let jaws = vec![place("1", "Clamp:1", "Clamp", None), place("1/2", "Jaw:1", "Jaw", Some("1")), place("1/3", "Jaw:2", "Jaw", Some("1"))];
        app.session.model.set_instances(jaws).unwrap();
        let jaw2 = Target::Part { label: "Jaw:2".into(), bodies: Vec::new(), component: Some("Jaw".into()), instance: Some("1/3".into()) };
        let rename = items(&app, &jaw2).into_iter().find(|i| picked(i) == Some(Action::Rename)).unwrap();
        assert_eq!(rename.shortcut, "F2");
        apply(&mut app, jaw2, Action::Rename);
        let (command, params) = open_form_of(&app);
        assert_eq!(command, "assembly.instance.rename");
        assert_eq!(params["instance"], "1/3", "{params}");
        let jaw = Target::Part { label: "Jaw".into(), bodies: Vec::new(), component: Some("Jaw".into()), instance: None };
        apply(&mut app, jaw, Action::Rename);
        assert_eq!(open_form_of(&app).1["component"], "Jaw");
    }

    /// Seed on a face opens Seed Faces, on an edge Seed Edges, each with that entity; it runs.
    #[test]
    fn seeding_a_face_or_an_edge_opens_its_form_with_it() {
        let (mut app, dir) = plate();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let body = bodies[0]["name"].as_str().unwrap().to_string();
        let face = GeometryRef { body: body.clone(), entity: Entity::Face(bodies[0]["faces"][0]["name"].as_str().unwrap().into()) };
        let edge = GeometryRef { body: body.clone(), entity: Entity::Edge(bodies[0]["edges"][0]["name"].as_str().unwrap().into()) };
        for (on, command, key) in [(face, "mesh.seed.face", "faces"), (edge, "mesh.seed.edge", "edges")] {
            let target = Target::SubGeometry(on.clone());
            assert!(items(&app, &target).iter().any(|i| picked(i) == Some(Action::SeedGeometry)));
            apply(&mut app, target, Action::SeedGeometry);
            let (opened, mut params) = open_form_of(&app);
            assert_eq!(opened, command);
            assert_eq!(params[key], json!([on]), "{params}");
            params["count"] = json!(4);
            app.dialog.as_mut().unwrap().text = params.to_string();
            submit(&mut app);
        }
        assert_eq!(app.session.model.seeds().len(), 2);
        // A vertex has no seed entry.
        let vertex = GeometryRef { body, entity: Entity::Vertex(bodies[0]["vertices"][0]["name"].as_str().unwrap().into()) };
        assert!(!items(&app, &Target::SubGeometry(vertex)).iter().any(|i| picked(i) == Some(Action::SeedGeometry)));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Check Geometry opens `geometry.check` for the body of a body or a face and it runs.
    #[test]
    fn check_geometry_opens_the_body_check() {
        let (mut app, dir) = plate();
        let (body, face) = face_of(&mut app);
        for target in [Target::Body(body.clone()), Target::SubGeometry(face)] {
            apply(&mut app, target, Action::CheckGeometry);
            assert_eq!(
                open_form_of(&app),
                (
                    "geometry.check".to_string(),
                    json!({"body": body, "short_edge": 0.3, "small_face": 0.1, "sliver": 0.3, "gap": 0.3, "parallel_angle": 10, "mark": true})
                )
            );
            submit(&mut app);
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Assign Material takes the clicked entity as a set and opens the section form with it; the
    /// section is made. A set offers it with its own name.
    #[test]
    fn assign_material_opens_the_section_form_with_the_entity_as_a_set() {
        let (mut app, dir) = plate();
        let (body, _) = face_of(&mut app);
        let ids = |app: &ModelApp| items(app, &Target::Body(body.clone())).into_iter().map(|i| i.id).collect::<Vec<_>>();
        assert!(!ids(&app).contains(&"assign_material".to_string()), "no material to assign");
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}})).unwrap();
        assert!(ids(&app).contains(&"assign_material".to_string()));
        apply(&mut app, Target::Body(body.clone()), Action::AssignMaterial);
        let (command, params) = open_form_of(&app);
        assert_eq!(command, "model.section.create");
        let set = params["set"].as_str().unwrap().to_string();
        app.dialog.as_mut().unwrap().text = json!({"name": "Plate", "kind": {"type": "solid"}, "material": "Steel", "set": set}).to_string();
        submit(&mut app);
        assert!(app.session.model.sections().contains_key("Plate") && app.session.model.set(&set).is_some());
        apply(&mut app, Target::Def(Def::Set, set.clone()), Action::AssignMaterial);
        assert_eq!(open_form_of(&app).1["set"], json!(set));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Inspect Quality on an element or a face opens `mesh.quality` for its element, on the mesh
    /// for all; Verify Set opens `mesh.verify` with the set; Move Nodes opens `mesh.node.move`
    /// with the node; each of these runs. Export STL opens its form (it needs a file path, so is
    /// not run).
    #[test]
    fn mesh_entries_open_their_forms() {
        let mut app = crate::browser::tests::every_kind();
        let element = *app.session.model.elements().keys().next().unwrap();
        apply(&mut app, Target::MeshEntity(Item::Element(element), true), Action::InspectQuality);
        assert_eq!(open_form_of(&app).1["elements"], json!([element]));
        submit(&mut app);
        let face = Item::Face(fieldcraft_model::ElementFace { element, face: 1 });
        apply(&mut app, Target::MeshEntity(face, true), Action::InspectQuality);
        assert_eq!(open_form_of(&app).1["elements"], json!([element]));
        app.close_dialog();
        apply(&mut app, Target::Mesh("Base".into()), Action::InspectQuality);
        let (command, params) = open_form_of(&app);
        assert_eq!(command, "mesh.quality");
        assert!(params.get("elements").is_none() && params.get("body").is_none(), "{params}");
        submit(&mut app);
        apply(&mut app, Target::Def(Def::Set, "tip".into()), Action::VerifySet);
        assert_eq!(open_form_of(&app).1["set"], json!("tip"));
        submit(&mut app);
        let node = *app.session.model.nodes().keys().next().unwrap();
        apply(&mut app, Target::MeshEntity(Item::Node(node), true), Action::Transform);
        let (command, mut params) = open_form_of(&app);
        assert_eq!((command.as_str(), &params["nodes"]), ("mesh.node.move", &json!([node])));
        params["by"] = json!([0, 0, 0]);
        app.dialog.as_mut().unwrap().text = params.to_string();
        submit(&mut app);
        apply(&mut app, Target::Mesh("Base".into()), Action::ExportStl);
        assert_eq!(open_form_of(&app).0, "mesh.export.stl");
    }

    /// A datum point at a node or at a vertex of the design opens `geometry.datum.point` with a
    /// `by` the command takes, and it is made.
    #[test]
    fn datum_point_at_a_node_or_a_vertex_is_made() {
        let mut app = crate::browser::tests::every_kind();
        let node = *app.session.model.nodes().keys().next().unwrap();
        apply(&mut app, Target::MeshEntity(Item::Node(node), true), Action::CreateDatumPoint);
        let (command, mut params) = open_form_of(&app);
        assert_eq!(command, "geometry.datum.point");
        assert_eq!(params["by"]["type"], json!("coordinates"), "{params}");
        params["name"] = json!("AtNode");
        app.dialog.as_mut().unwrap().text = params.to_string();
        submit(&mut app);
        assert!(app.session.model.datum("AtNode").is_some());
        let (mut app, dir) = plate();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let vertex = GeometryRef {
            body: bodies[0]["name"].as_str().unwrap().into(),
            entity: Entity::Vertex(bodies[0]["vertices"][0]["name"].as_str().unwrap().into()),
        };
        apply(&mut app, Target::SubGeometry(vertex), Action::CreateDatumPoint);
        let (_, mut params) = open_form_of(&app);
        assert_eq!(params["by"]["type"], json!("vertex"), "{params}");
        params["name"] = json!("AtVertex");
        app.dialog.as_mut().unwrap().text = params.to_string();
        submit(&mut app);
        assert!(app.session.model.datum("AtVertex").is_some());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Every entry of every target's menu is an action the menu knows and has a hover text.
    #[test]
    fn every_entry_has_an_action_and_a_hover_text() {
        let (mut app, dir) = plate();
        let (body, face) = face_of(&mut app);
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}})).unwrap();
        let targets = [
            Target::Body(body),
            Target::SubGeometry(face),
            Target::MeshEntity(Item::Node(1), true),
            Target::MeshEntity(Item::Element(1), true),
            Target::MultiSelection { bodies: vec!["Plate".into()], filter: Some(Filter::Elements) },
            Target::MultiSelection { bodies: Vec::new(), filter: Some(Filter::Nodes) },
            Target::ViewportBackground,
            Target::Def(Def::Datum, "Mid".into()),
        ];
        for target in targets {
            for entry in items(&app, &target).into_iter().filter(|i| i.id != "-") {
                assert!(picked(&entry).is_some(), "{target:?}: {}", entry.id);
                assert!(entry.tip.is_some(), "{target:?}: {} has no hover text", entry.id);
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A right click on one of several selected items targets the selection, with the bodies and
    /// the one filter it holds, not a copy of its items; a click on another item targets that item.
    #[test]
    fn a_right_click_targets_the_selection_only_when_it_is_on_it() {
        let selected = |names: &[&str]| -> Selection {
            let mut s = Selection::default();
            s.apply(names.iter().map(|n| Item::Geometry(GeometryRef { body: (*n).into(), entity: Entity::Body })), Mode::Replace);
            s
        };
        let two = selected(&["A", "B"]);
        let on = |n: &str| Item::Geometry(GeometryRef { body: n.into(), entity: Entity::Body });
        assert_eq!(
            Target::of_click(&on("A"), &two, &fieldcraft_model::Model::default()),
            Target::MultiSelection { bodies: vec!["A".into(), "B".into()], filter: Some(Filter::Bodies) }
        );
        assert_eq!(Target::of_click(&on("C"), &two, &fieldcraft_model::Model::default()), Target::Body("C".into()), "outside the selection");
        assert_eq!(
            Target::of_click(&on("A"), &selected(&["A"]), &fieldcraft_model::Model::default()),
            Target::Body("A".into()),
            "one item is no selection"
        );
        let mut nodes = Selection::default();
        nodes.apply((1..=3).map(Item::Node), Mode::Replace);
        assert_eq!(
            Target::of_click(&Item::Node(2), &nodes, &fieldcraft_model::Model::default()),
            Target::MultiSelection { bodies: Vec::new(), filter: Some(Filter::Nodes) }
        );
        assert_eq!(Target::from_item(&Item::Node(9), &fieldcraft_model::Model::default()), Target::MeshEntity(Item::Node(9), true));
    }

    /// On several selected items the menu acts on the selection: Isolate Bodies shows only the
    /// bodies of the selection, Inspect Quality opens `mesh.quality` with the selected elements,
    /// Move Nodes `mesh.node.move` with the selected nodes, and the menu has one Create Set entry.
    #[test]
    fn a_multi_selection_menu_acts_on_what_is_selected() {
        let (mut app, dir) = plate();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let body = bodies[0]["name"].as_str().unwrap().to_string();
        let face = Item::Geometry(GeometryRef { body: body.clone(), entity: Entity::Face(bodies[0]["faces"][0]["name"].as_str().unwrap().into()) });
        let edge = Item::Geometry(GeometryRef { body: body.clone(), entity: Entity::Edge(bodies[0]["edges"][0]["name"].as_str().unwrap().into()) });
        app.select([face.clone(), edge], Mode::Replace);
        let target = Target::of_click(&face, &app.pick.selection, &app.session.model);
        let entries = items(&app, &target);
        assert!(entries.iter().filter(|i| i.label.to_lowercase().starts_with("create set")).count() == 0, "the viewport menu adds the one");
        let isolate = entries.iter().find(|i| i.id == "isolate").expect("Isolate Bodies");
        assert_eq!(picked(isolate), Some(Action::Isolate));
        app.run("view.hide", json!({"items": [{"kind": "body", "name": body}]})).unwrap();
        apply(&mut app, target, Action::Isolate);
        assert!(app.session.shows(ItemKind::Body, &body));
        let _ = std::fs::remove_dir_all(&dir);

        let mut app = crate::browser::tests::every_kind();
        let elements: Vec<u32> = app.session.model.elements().keys().copied().take(2).collect();
        let nodes: Vec<u32> = app.session.model.nodes().keys().copied().take(3).collect();
        app.select(elements.iter().map(|e| Item::Element(*e)), Mode::Replace);
        let target = Target::of_click(&Item::Element(elements[0]), &app.pick.selection, &app.session.model);
        apply(&mut app, target, Action::InspectQuality);
        assert_eq!(open_form_of(&app).1["elements"], json!(elements));
        submit(&mut app);
        app.select(nodes.iter().map(|n| Item::Node(*n)), Mode::Replace);
        let target = Target::of_click(&Item::Node(nodes[0]), &app.pick.selection, &app.session.model);
        apply(&mut app, target, Action::Transform);
        let (command, mut params) = open_form_of(&app);
        assert_eq!((command.as_str(), &params["nodes"]), ("mesh.node.move", &json!(nodes)));
        params["by"] = json!([0, 0, 0]);
        app.dialog.as_mut().unwrap().text = params.to_string();
        submit(&mut app);
    }
}
