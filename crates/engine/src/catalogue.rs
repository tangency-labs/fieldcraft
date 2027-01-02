//! The capability catalogue: everything FieldCraft does or will do, in one table.
//!
//! Each [`Capability`] is a toolbar entry: its tab and panel, its label and one-line tip, and
//! either the command of the same id it runs ([`Status::Ready`]) or the milestone that brings it
//! ([`Status::Planned`], shown greyed as "Coming soon"). Planned entries are not commands: a
//! command always runs. The icon of an entry is `assets/icons/<id>.svg`.
//!
//! Every registered command is claimed here, as an entry's command or as one of its related
//! commands ([`Capability::more`], the entry's drop-down); the tests check it. A new command
//! claims its place by turning its planned entry into a ready one (or by adding an entry with
//! an icon), see `docs/features.md`.

use std::fmt::Write;

use serde::{Deserialize, Serialize};

/// The toolbar tabs, in the order of an analyst's workflow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Tab {
    #[default]
    Geometry,
    Mesh,
    Materials,
    Interactions,
    Loads,
    Steps,
    View,
    Graphs,
    Evaluate,
    Export,
    Tools,
}

impl Tab {
    pub const ALL: [Tab; 11] = [
        Tab::Geometry,
        Tab::Mesh,
        Tab::Materials,
        Tab::Interactions,
        Tab::Loads,
        Tab::Steps,
        Tab::View,
        Tab::Graphs,
        Tab::Evaluate,
        Tab::Export,
        Tab::Tools,
    ];

    /// Its id in JSON (`loads`).
    pub fn id(self) -> &'static str {
        match self {
            Tab::Geometry => "geometry",
            Tab::Mesh => "mesh",
            Tab::Materials => "materials",
            Tab::Interactions => "interactions",
            Tab::Loads => "loads",
            Tab::Steps => "steps",
            Tab::View => "view",
            Tab::Graphs => "graphs",
            Tab::Evaluate => "evaluate",
            Tab::Export => "export",
            Tab::Tools => "tools",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Tab::Geometry => "Geometry",
            Tab::Mesh => "Mesh",
            Tab::Materials => "Materials",
            Tab::Interactions => "Interactions",
            Tab::Loads => "Loads & BCs",
            Tab::Steps => "Steps",
            Tab::View => "View",
            Tab::Graphs => "Graphs",
            Tab::Evaluate => "Evaluate",
            Tab::Export => "Export",
            Tab::Tools => "Tools",
        }
    }
}

/// The workspaces: one per stage of an analysis, each a set of toolbar tabs. Tools is on every
/// workspace.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Workspace {
    /// Geometry and meshing.
    #[default]
    Mesh,
    /// Materials, interactions, loads, boundary conditions and steps.
    Model,
    /// Looking at, measuring and exporting results.
    Results,
}

impl Workspace {
    pub const ALL: [Workspace; 3] = [Workspace::Mesh, Workspace::Model, Workspace::Results];

    pub fn label(self) -> &'static str {
        match self {
            Workspace::Mesh => "Mesh",
            Workspace::Model => "Model",
            Workspace::Results => "Results",
        }
    }

    /// One line: what it is for.
    pub fn about(self) -> &'static str {
        match self {
            Workspace::Mesh => "Open geometry and mesh it",
            Workspace::Model => "Materials, interactions, loads, boundary conditions and steps",
            Workspace::Results => "Shapes, contours, graphs, measurements and exports",
        }
    }

    /// Its tabs, in order.
    pub fn tabs(self) -> &'static [Tab] {
        match self {
            Workspace::Mesh => &[Tab::Geometry, Tab::Mesh, Tab::Tools],
            Workspace::Model => &[Tab::Materials, Tab::Interactions, Tab::Loads, Tab::Steps, Tab::Tools],
            Workspace::Results => &[Tab::View, Tab::Graphs, Tab::Evaluate, Tab::Export, Tab::Tools],
        }
    }

    /// The workspace that shows `tab`: `current` when it does, else the first that does.
    pub fn showing(tab: Tab, current: Workspace) -> Workspace {
        if current.tabs().contains(&tab) { current } else { Workspace::ALL.into_iter().find(|w| w.tabs().contains(&tab)).unwrap_or(current) }
    }

    /// The catalogue entry whose icon stands for the workspace.
    pub fn icon(self) -> &'static str {
        match self {
            Workspace::Mesh => "mesh.hex.generate",
            Workspace::Model => "model.material.plasticity",
            Workspace::Results => "results.contour",
        }
    }
}

/// Whether an entry runs today.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    /// Runs the command whose id is the entry's.
    Ready,
    /// Coming in this roadmap milestone (`M2`…).
    Planned { milestone: &'static str },
    /// Runs `deck.write` with this `format` once `fieldcraft_decks::FORMATS` has a writer for it;
    /// until then coming in `milestone`.
    Deck { format: &'static str, milestone: &'static str },
    /// Runs `command` (another entry's), its form preset to one variant: `preset` is the JSON
    /// object it starts with (`{"hyperelastic": {"type": "neo_hookean"}}`; a test parses each).
    Variant { command: &'static str, preset: &'static str },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Capability {
    /// Our own dotted id; also the icon's file name.
    pub id: &'static str,
    pub label: &'static str,
    /// The button's label; empty means `label`.
    pub short: &'static str,
    pub tab: Tab,
    pub panel: &'static str,
    /// One line: what it does.
    pub tip: &'static str,
    pub status: Status,
    /// Related commands in the entry's drop-down (edit, delete…).
    pub more: &'static [&'static str],
    /// Commands the entry's own form covers (an option of it does the same), or that act on what
    /// it makes from the browser's item menu (edit, delete): claimed by the entry for the command
    /// search and the ribbon's stage, but not listed in the ribbon.
    pub covers: &'static [&'static str],
    /// A row of its group's drop-down only, never a button (a planned option of the group's
    /// main command).
    pub row_only: bool,
}

impl Capability {
    /// The same entry with a short button label (the tooltip and the search keep the full one).
    pub const fn short(self, short: &'static str) -> Capability {
        Capability { short, ..self }
    }

    /// The same entry as a drop-down row only ([`Capability::row_only`]).
    pub const fn row_only(self) -> Capability {
        Capability { row_only: true, ..self }
    }

    /// The label on the ribbon's button.
    pub fn button_label(&self) -> &'static str {
        if self.short.is_empty() { self.label } else { self.short }
    }

    /// The command it runs; `None` while it is coming soon.
    pub fn command(&self) -> Option<&'static str> {
        match self.status {
            Status::Ready => Some(self.id),
            Status::Planned { .. } => None,
            Status::Deck { format, .. } => fieldcraft_decks::format(format).map(|_| crate::cmd::deck::WRITE.id),
            Status::Variant { command, .. } => Some(command),
        }
    }

    /// The parameters its command starts with (an object; empty for most entries).
    pub fn preset(&self) -> serde_json::Value {
        match self.status {
            Status::Deck { format, .. } => serde_json::json!({ "format": format }),
            Status::Variant { preset, .. } => {
                serde_json::from_str(preset).ok().filter(serde_json::Value::is_object).unwrap_or_else(|| serde_json::json!({}))
            }
            Status::Ready | Status::Planned { .. } => serde_json::json!({}),
        }
    }

    /// The milestone that brings it, while it is coming soon.
    pub fn milestone(&self) -> Option<&'static str> {
        match self.status {
            Status::Planned { milestone } => Some(milestone),
            Status::Deck { milestone, .. } if self.command().is_none() => Some(milestone),
            Status::Ready | Status::Deck { .. } | Status::Variant { .. } => None,
        }
    }

    /// The hover text: label and tip, or when it comes.
    pub fn tooltip(&self) -> String {
        match (self.command(), self.milestone()) {
            (Some(_), _) => format!("{}\n{}", self.label, self.tip),
            (None, m) => format!("{} — coming soon ({})\n{}", self.label, m.unwrap_or("later"), self.tip),
        }
    }
}

const fn ready(id: &'static str, label: &'static str, tab: Tab, panel: &'static str, tip: &'static str) -> Capability {
    Capability { id, label, short: "", tab, panel, tip, status: Status::Ready, more: &[], covers: &[], row_only: false }
}

const fn ready_more(
    id: &'static str,
    label: &'static str,
    tab: Tab,
    panel: &'static str,
    tip: &'static str,
    more: &'static [&'static str],
) -> Capability {
    Capability { more, ..ready(id, label, tab, panel, tip) }
}

const fn covering(
    id: &'static str,
    label: &'static str,
    tab: Tab,
    panel: &'static str,
    tip: &'static str,
    covers: &'static [&'static str],
) -> Capability {
    Capability { covers, ..ready(id, label, tab, panel, tip) }
}

const fn soon(id: &'static str, label: &'static str, tab: Tab, panel: &'static str, milestone: &'static str, tip: &'static str) -> Capability {
    Capability { id, label, short: "", tab, panel, tip, status: Status::Planned { milestone }, more: &[], covers: &[], row_only: false }
}

/// An entry running another entry's `command`, its form preset to one variant (`preset`, a JSON
/// object as text).
const fn variant(
    id: &'static str,
    label: &'static str,
    tab: Tab,
    panel: &'static str,
    tip: &'static str,
    command: &'static str,
    preset: &'static str,
) -> Capability {
    Capability { id, label, short: "", tab, panel, tip, status: Status::Variant { command, preset }, more: &[], covers: &[], row_only: false }
}

const fn deck(id: &'static str, label: &'static str, tab: Tab, panel: &'static str, format: &'static str, tip: &'static str) -> Capability {
    Capability { id, label, short: "", tab, panel, tip, status: Status::Deck { format, milestone: "M3" }, more: &[], covers: &[], row_only: false }
}

use Tab::*;

/// Every capability in toolbar order: grouped by tab (in [`Tab::ALL`] order), then by panel.
pub static CATALOGUE: &[Capability] = &[
    ready(
        "geometry.open",
        "Open Design",
        Geometry,
        "Import",
        "Open a SolidCraft design or CAD file (STEP, IGES, FreeCAD, Rhino) with named faces and placed bodies",
    ).short("Open"),
    ready("geometry.import.mesh", "Triangle Mesh", Geometry, "Import", "Read a triangle surface (3MF, STL, OBJ, PLY, glTF)").short("Import Mesh"),
    ready_more(
        "geometry.bodies",
        "Bodies",
        Geometry,
        "Inspect",
        "List the open design's bodies, volumes and named faces, edges and vertices",
        &["geometry.centre", "geometry.features"],
    ),
    ready(
        "geometry.check",
        "Check Geometry",
        Geometry,
        "Inspect",
        "Short edges, small and sliver faces and near faces against the element size, located",
    ).short("Check"),
    ready(
        "mesh.surface.check",
        "Check Surface",
        Geometry,
        "Inspect",
        "Weld, closed, manifold, orientation and self-intersection checks; feature edges",
    ).short("Surface Check"),
    ready("geometry.tessellate", "Tessellate", Geometry, "Inspect", "Tessellate a body into a face-tagged boundary surface"),
    // Edit and delete of datums and partitions are on the browser's item menu, not the ribbon.
    covering(
        "geometry.datum",
        "Datum Plane",
        Geometry,
        "Reference",
        "A datum plane: principal plane and offset, three points or datum points, point and normal, normal to an axis",
        &["geometry.datum.edit", "geometry.datum.delete", "geometry.datum.suppress"],
    ).short("Plane"),
    covering(
        "geometry.datum.axis",
        "Datum Axis",
        Geometry,
        "Reference",
        "A datum axis: principal axis, two points or datum points, point and direction",
        &["geometry.datum.axis.edit"],
    ).short("Axis"),
    covering(
        "geometry.datum.point",
        "Datum Point",
        Geometry,
        "Reference",
        "A datum point: coordinates, a mesh vertex, along an edge, a face's centre, an axis through a plane",
        &["geometry.datum.point.edit"],
    ).short("Point"),
    covering(
        "geometry.partition",
        "Partition",
        Geometry,
        "Reference",
        "Cut bodies into cells by a datum plane; the two faces of each cut are paired by name",
        &["geometry.partition.delete", "geometry.partition.suppress"],
    ),
    covering(
        "geometry.faces.merge",
        "Merge Faces",
        Geometry,
        "Clean up",
        "Mesh adjacent faces as one (virtual topology): a fillet in pieces, a face split by an imprint; the B-rep is unchanged",
        &["geometry.faces.merge.delete"],
    ),
    ready(
        "geometry.face.absorb",
        "Absorb Faces",
        Geometry,
        "Clean up",
        "Absorb tiny and sliver faces into a neighbour for meshing, one picked or every one Check Geometry found",
    ).short("Absorb"),
    covering(
        "geometry.face.split",
        "Split Face",
        Geometry,
        "Clean up",
        "Split a face along a datum plane for meshing only: two faces on its surface, the cut an edge between them",
        &["geometry.face.split.delete"],
    ),
    // Propose lists the candidates with each one on or off (the live list Defeature is made from).
    Capability {
        more: &["geometry.defeature.propose"],
        ..covering(
            "geometry.defeature",
            "Defeature",
            Geometry,
            "Clean up",
            "Take small holes, fillets, chamfers and bosses out for meshing, from a proposal list with each one on or off",
            &["geometry.defeature.delete"],
        )
    },
    covering(
        "geometry.stitch",
        "Stitch",
        Geometry,
        "Clean up",
        "Close an imported surface's gaps under a tolerance: open points welded, T-junctions split",
        &["geometry.stitch.delete"],
    ),
    // Propose lists the walls first, the clear ones and those to decide.
    Capability {
        more: &["geometry.midsurface.propose"],
        ..covering(
            "geometry.midsurface",
            "Midsurface",
            Geometry,
            "Clean up",
            "Turn a thin-walled solid into surfaces halfway through its walls for shell meshes, each with its thickness",
            &["geometry.midsurface.delete"],
        )
    },
    covering("assembly.instance", "Instances", Geometry, "Parts", "Part instances placed from SolidCraft occurrences", &["assembly.instance.rename"])
        .short("Instance"),
    ready(
        "assembly.instance.set",
        "Set from Instance",
        Geometry,
        "Parts",
        "A named geometry set holding the bodies of one part instance, or of every instance of a component",
    ).short("Instance Set"),
    soon("assembly.instance.move", "Position", Geometry, "Parts", "M7", "Move or rotate a part instance"),
    soon("assembly.instance.pattern", "Pattern", Geometry, "Parts", "M7", "Linear or circular copies of a part instance"),
    ready_more(
        "model.set.create",
        "Set",
        Geometry,
        "Regions",
        "A set of nodes, elements and faces, or of named geometry that survives remeshing",
        &["model.set.edit", "model.set.delete", "model.set.resolve", "mesh.on_geometry"],
    ),
    ready_more(
        "model.reference_point.create",
        "Reference Point",
        Geometry,
        "Regions",
        "A reference point for couplings, loads and boundary conditions",
        &["model.reference_point.edit", "model.reference_point.delete"],
    ).short("Ref. Point"),
    ready_more(
        "model.fluid_domain.create",
        "Fluid Domain",
        Geometry,
        "Regions",
        "The box of fluid cells, its fluid, and the obstacle bodies voxelised from their face-tagged surfaces",
        &[
            "model.fluid_domain.edit",
            "model.fluid_domain.delete",
            "model.fluid_domain.refine",
            "model.fluid_region.create",
            "model.fluid_region.edit",
            "model.fluid_region.delete",
        ],
    ),
    ready("geometry.export.step", "Export Named STEP", Geometry, "Export", "Write placed CAD bodies and named geometry sets to a flat STEP file").short("STEP"),
    covering(
        "mesh.hex.generate",
        "Hex Mesh",
        Mesh,
        "Volume",
        "Structured hex mesh of a body: automatic, or extruded, swept, revolved, mapped or decomposed (the Method drop-down)",
        &["mesh.hex.mapped", "mesh.hex.detect", "mesh.hex.extrude", "mesh.hex.sweep"],
    ).short("Hex"),
    ready(
        "mesh.tet.generate",
        "Tet Mesh",
        Mesh,
        "Volume",
        "Generate Tet4 or Tet10 meshes with automatic or independent boundaries, or require shared Tet4 faces on selected planar CAD interfaces",
    ).short("Tet"),
    covering(
        "mesh.cells",
        "Partitioned Mesh",
        Mesh,
        "Volume",
        "One mesh of a partitioned part, a method per cell (hex, tet, or all hex as conforming blocks); cells joined across partitions, tet cells to hex cells through conforming pyramids",
        &["mesh.hex.blocks"],
    ).short("Partitioned"),
    ready(
        "mesh.hex.octree",
        "Octree Hex",
        Mesh,
        "Volume",
        "Unstructured all-hex mesh of any part: adaptive grid, boundary layers on every sharp edge, untangled and proven valid",
    )
    .short("Octree")
    .row_only(),
    variant(
        "mesh.hex.sweep",
        "Sweep Hex",
        Mesh,
        "Volume",
        "Structured hex mesh of a body swept from a source face to a target face: Hex Mesh with the Sweep method",
        "mesh.hex.generate",
        r#"{"method": "sweep"}"#,
    )
    .short("Sweep")
    .row_only(),
    variant(
        "mesh.hex.revolve",
        "Revolve Hex",
        Mesh,
        "Volume",
        "Structured hex mesh of a body revolved about an axis: Hex Mesh with the Revolve method",
        "mesh.hex.generate",
        r#"{"method": "revolve"}"#,
    )
    .short("Revolve")
    .row_only(),
    ready_more(
        "mesh.plan",
        "Mesh Plan",
        Mesh,
        "Volume",
        "A hex-meshing plan from the features that built a body (sweeps, blocks, O-grids, layers, imprints, copies); saved, editable, applied with the structured meshers",
        &["mesh.plan.apply", "mesh.plan.delete"],
    )
    .row_only(),
    ready_more(
        "mesh.block",
        "Mesh Block",
        Mesh,
        "Volume",
        "A mapped block of hex, wedge or quad elements between corner points; projection blocking (a block topology projected onto the part)",
        &["mesh.hex.project"],
    )
    .row_only(),
    soon("mesh.hex.loft", "Loft Hex", Mesh, "Volume", "M5", "Structured hex mesh of a body lofted between unlike cross-sections").short("Loft").row_only(),
    soon(
        "mesh.hex.decompose",
        "Decompose",
        Mesh,
        "Volume",
        "M5",
        "Find sweepable and mappable regions of 3D parts (extruded cross-sections are already cut into blocks by Hex Mesh)",
    )
    .row_only(),
    soon("mesh.hex.dominant", "Hex-Dominant", Mesh, "Volume", "M6", "Hex-dominant mesh by recombining tets").row_only(),
    soon("mesh.hex.polycube", "Polycube", Mesh, "Volume", "M6", "Polycube hex mesh of blocky parts").row_only(),
    soon("mesh.quad.faces", "Quad Faces", Mesh, "Volume", "M5", "All-quad meshes of faces on shared edge nodes, for the structured hex meshers").row_only(),
    ready("mesh.delaunay.points", "Delaunay Points", Mesh, "Volume", "Delaunay tetrahedralization of a point list (debugging aid)").row_only(),
    soon("mesh.order.quadratic", "Quadratic", Mesh, "Volume", "M2", "Second-order elements with mid-side nodes on the geometry").row_only(),
    covering(
        "mesh.shell",
        "Tri Surface Mesh",
        Mesh,
        "Surface",
        "Triangle (tri3) mesh of surfaces (midsurfaces) or a solid's skin: conforming where bodies share an edge, faces and edges tagged; the section decides what the elements are",
        &["mesh.planar"],
    )
    .short("Tri"),
    variant(
        "mesh.shell.quad",
        "Quad Surface Mesh",
        Mesh,
        "Surface",
        "All-quadrilateral (quad4) mesh of surfaces or a solid's skin: the triangle mesh recombined in pairs and split once, conforming where bodies share an edge",
        "mesh.shell",
        r#"{"kind": "quad4"}"#,
    )
    .short("Quad"),
    variant(
        "mesh.shell.quad_dominant",
        "Quad-Dominant Surface Mesh",
        Mesh,
        "Surface",
        "Mostly quadrilaterals with a few triangles where the surface needs them: the triangle mesh recombined in pairs at the size, four-sided faces mapped on their side nodes, conforming where bodies share an edge",
        "mesh.shell",
        r#"{"kind": "quad4", "method": "fast", "allow_triangles": true}"#,
    )
    .short("Quad Dominant"),
    ready(
        "mesh.line.generate",
        "Line Mesh",
        Mesh,
        "Line",
        "Beam or truss elements along the curves of a 2D or 3D sketch, the edges of a body (sharing its mesh's nodes) or SolidCraft frame members (with their sections and orientations): nodes on the curves, joined where curves meet, crossings reported, tagged so sets on the curves follow a re-mesh",
    )
    .short("Line"),
    ready_more(
        "mesh.seed.edge",
        "Seed Edges",
        Mesh,
        "Seed",
        "Element counts or sizes per design edge, or on every edge of a face, with bias and an exact, minimum or free constraint; the meshers honour them",
        &["mesh.seed.clear", "mesh.seed.list"],
    ).short("Edge Seeds"),
    ready_more(
        "mesh.size.set",
        "Local Size",
        Mesh,
        "Seed",
        "Element size on faces or bodies, in a box or in a sphere, growing away at a set rate; every mesher honours it",
        &["mesh.size.clear", "mesh.size.list"],
    ),
    ready_more("mesh.size.global", "Global Size", Mesh, "Seed", "One element size for the whole model; every mesher starts from it", &["mesh.size.global.clear"])
        .short("Global"),
    soon("mesh.size.adapt", "Curvature", Mesh, "Seed", "M2", "Refine by curvature and proximity").short("Adapt"),
    ready("mesh.seed.face", "Seed Faces", Mesh, "Seed", "Seed every edge of design faces to a count or size, with bias"),
    ready("mesh.size.growth", "Size Growth", Mesh, "Seed", "The size field's growth rate away from a size control or an edge seed"),
    ready_more(
        "mesh.node.relax",
        "Relax Nodes",
        Mesh,
        "Improve",
        "Relax the nodes inside a sphere to fix spikes and slivers; surface nodes slide on the geometry; kept as a field to apply again after a remesh",
        &["mesh.node.relax.apply", "mesh.node.relax.delete"],
    ).short("Relax"),
    ready(
        "mesh.node.move",
        "Move Nodes",
        Mesh,
        "Improve",
        "Drag nodes of the mesh, the nodes round them following by a falloff or harmonically, on the geometry; the original drawn as a ghost and the elements coloured by how their quality changes",
    ).short("Move"),
    soon("mesh.smooth", "Smooth", Mesh, "Improve", "M6", "Smooth node positions, keeping every element valid"),
    soon("mesh.untangle", "Untangle", Mesh, "Improve", "M6", "Repair inverted elements"),
    soon("mesh.layers", "Layers", Mesh, "Improve", "M6", "Boundary padding and layers through thin walls"),
    ready_more("mesh.node.add", "Node", Mesh, "Edit", "Add a node", &["mesh.node.remove"]).short("Add Node"),
    ready_more(
        "mesh.member.create",
        "Straight Member",
        Mesh,
        "Edit",
        "Mesh a straight member between two nodes",
        &["mesh.member.array", "mesh.member.subdivide", "mesh.member.extrude"],
    ),
    ready_more("mesh.element.add", "Element", Mesh, "Edit", "Add an element on existing nodes", &["mesh.element.remove", "mesh.clear"]).short("Add Element"),
    ready("mesh.mirror", "Mirror Mesh", Mesh, "Edit", "Mirror a body's mesh across a plane, joined on the plane (mesh half a symmetric part)").short("Mirror"),
    ready_more(
        "mesh.node.merge",
        "Merge Nodes",
        Mesh,
        "Edit",
        "Merge coincident nodes, keeping sets, loads and boundary conditions on the survivors; check for duplicates and cracks, renumber",
        &["mesh.renumber"],
    ).short("Merge"),
    soon("mesh.region.remesh", "Remesh Region", Mesh, "Edit", "M6", "Remesh a region in place; split and collapse elements").short("Remesh"),
    ready_more("mesh.tag", "Tag Geometry", Mesh, "Edit", "Tag elements, faces, edges and nodes with the geometry they mesh", &["mesh.tag.clear"]).short("Tag"),
    ready("mesh.import.orphan", "Orphan Mesh", Mesh, "Edit", "Import a mesh without geometry (Gmsh MSH 4.1)"),
    ready("mesh.quality", "Quality", Mesh, "Check", "Quality metrics and the certified validity check, failing elements listed"),
    ready(
        "mesh.quality.mark",
        "Mark Bad Elements",
        Mesh,
        "Check",
        "Mark the elements below quality limits as a set, located and drawn in the marker colour",
    ).short("Bad Elements"),
    ready("mesh.verify", "Verify Set", Mesh, "Check", "Quality metrics and the certified validity check of one set's elements, the worst listed").short("Verify"),
    ready("mesh.check.duplicates", "Check Duplicates", Mesh, "Check", "Check the mesh for coincident nodes and cracks, changing nothing"),
    ready_more(
        "model.material.create",
        "Material",
        Materials,
        "Materials",
        "Elastic (isotropic, orthotropic) material with density; hyperelasticity for nonlinear steps; temperature tables; Tait PVT behaviour; a fluid's viscosity, and latent heat where it melts and freezes",
        &[
            "model.material.edit",
            "model.material.delete",
            "model.material.pvt",
            "model.material.specific_volume",
            "model.material.phase_change",
        ],
    ),
    ready("model.material.strength", "Material strength", Materials, "Materials", "Explicit yield and ultimate tensile strengths"),
    ready("model.material.plasticity", "Plasticity", Materials, "Materials", "Von Mises plasticity: bilinear, hardening table or Johnson–Cook"),
    ready(
        "model.material.fatigue",
        "Fatigue Data",
        Materials,
        "Materials",
        "Stress-life (S-N) data: a Basquin or tabulated curve and endurance limit, for fatigue post-processing",
    ),
    variant(
        "model.material.hyperelastic",
        "Hyperelastic",
        Materials,
        "Materials",
        "A rubber-like material for nonlinear steps: neo-Hookean, Mooney–Rivlin or Yeoh on the isotropic constants",
        "model.material.create",
        r#"{"hyperelastic": {"type": "neo_hookean"}}"#,
    ),
    ready("model.material.damage", "Damage", Materials, "Materials", "Johnson–Cook damage and element erosion"),
    variant(
        "model.material.thermal",
        "Thermal",
        Materials,
        "Materials",
        "A material with conductivity, specific heat and expansion, for heat transfer and thermal stress",
        "model.material.create",
        r#"{"thermal": {}}"#,
    ),
    soon(
        "model.material.eos",
        "Equation of State",
        Materials,
        "Materials",
        "M11",
        "Polynomial, ideal gas, Mie–Grüneisen, JWL and tabulated equations of state",
    ).short("EOS"),
    variant(
        "model.material.electromagnetic",
        "Electromagnetic",
        Materials,
        "Materials",
        "A material's relative permittivity, permeability and in-plane magnetization, for cavity and magnetostatic steps",
        "model.material.create",
        // No elastic constants: a cavity's materials need none.
        r#"{"elastic": null, "electromagnetic": {}}"#,
    ),
    ready_more(
        "model.material.library.add",
        "Add Library Material",
        Materials,
        "Materials",
        "Add a material from the built-in library of standard steels and alloys",
        &["model.material.library.list"],
    ),
    soon("model.material.calibrate", "Calibrate", Materials, "Materials", "M17", "Fit material constants to test data"),
    ready_more(
        "model.section.create",
        "Section",
        Materials,
        "Sections",
        "Solid, shell (shell thickness), beam, rod, 2D (plane stress, plane strain, axisymmetric) or axisymmetric shell section assigned to a set, with its element formulation",
        &["model.section.edit", "model.section.delete", "model.beam.orientation", "model.beam.orientation.clear"],
    ),
    soon("model.section.composite", "Composite", Materials, "Sections", "M8", "Composite layups and continuum shells"),
    ready(
        "model.section.compute",
        "Section Properties",
        Materials,
        "Sections",
        "A beam section's area, second moments, principal axes, torsion constant, shear centre, warping constant and shear flexibility, computed from its outline",
    ).short("Compute"),
    ready_more(
        "model.section.outline.create",
        "Outline Section",
        Materials,
        "Sections",
        "A beam section of any shape, angles, channels and tees included, from the points of its outline, a closed sketch or a DXF drawing",
        &["model.section.outline.edit", "model.section.outline.preview"],
    ).short("Outline"),
    soon("model.orientation", "Orientation", Materials, "Sections", "M8", "Material orientations"),
    ready_more(
        "interaction.bond",
        "Bond",
        Interactions,
        "Constraints",
        "Hold two bodies of the design to each other where their faces touch, bonded or sliding (grid solve)",
        &["interaction.bond.edit", "interaction.bond.delete"],
    ),
    ready("interaction.bond.find", "Find Bonds", Interactions, "Constraints", "Find where faces of the design's bodies touch, and bond them"),
    ready_more(
        "model.cyclic_symmetry.create",
        "Cyclic Symmetry",
        Interactions,
        "Constraints",
        "Model one sector of a rotationally periodic part: its low and high cuts paired node by node about the axis",
        &["model.cyclic_symmetry.delete"],
    ),
    ready_more(
        "interaction.tie",
        "Tie",
        Interactions,
        "Constraints",
        "Tie non-matching meshes together (dual mortar constraints)",
        &["interaction.tie.edit", "interaction.tie.delete"],
    ),
    ready_more(
        "model.coupling.create",
        "Coupling",
        Interactions,
        "Constraints",
        "Kinematic or distributing coupling of a set to a reference point",
        &["model.coupling.edit", "model.coupling.delete"],
    ),
    ready_more(
        "interaction.rigid_wall",
        "Rigid Wall",
        Interactions,
        "Constraints",
        "A fixed rigid plane a set's nodes cannot pass, with friction, in an explicit dynamics step",
        &["interaction.rigid_wall.edit", "interaction.rigid_wall.delete"],
    ),
    ready_more(
        "interaction.contact.general",
        "General Contact",
        Interactions,
        "Contact",
        "Contact between everything that may touch, or self contact of a surface, with friction (explicit dynamics and nonlinear static steps)",
        &["interaction.contact.edit", "interaction.contact.delete"],
    ).short("General"),
    // Its edit and delete rows are General Contact's: they act on contacts of either kind.
    ready(
        "interaction.contact.pair",
        "Contact Pair",
        Interactions,
        "Contact",
        "Contact between two surfaces: with friction in explicit dynamics, mortar contact with friction in nonlinear static steps",
    ).short("Pair"),
    ready(
        "interaction.contact.find",
        "Find Contacts",
        Interactions,
        "Contact",
        "Find the parts of the mesh that touch, and make contact pairs of them",
    ).short("Find"),
    ready_more(
        "model.spring.create",
        "Spring",
        Interactions,
        "Connectors",
        "Spring or dashpot to the ground or between two points, along a direction or their line",
        &["model.spring.edit", "model.spring.delete"],
    ),
    ready_more(
        "model.mass.create",
        "Point Mass",
        Interactions,
        "Connectors",
        "Point mass and rotary inertia at nodes or a reference point",
        &["model.mass.edit", "model.mass.delete"],
    ).short("Mass"),
    ready_more(
        "model.connector.create",
        "Connector",
        Interactions,
        "Connectors",
        "Mechanical joint, rigid link or 6-DOF bushing between points or to the ground",
        &["model.connector.edit", "model.connector.delete"],
    ),
    soon("interaction.bolt", "Bolt Load", Interactions, "Connectors", "M7", "Bolt pretension").short("Bolt"),
    soon("interaction.bolt.pretension", "Bolt Pretension", Interactions, "Connectors", "M7", "Pretension a bolt"),
    soon("interaction.weld", "Weld", Interactions, "Connectors", "M7", "Weld connections"),
    soon("interaction.fsi", "FSI Interface", Interactions, "Coupled", "M13", "The fluid–structure interface").short("Fluid–Structure"),
    ready_more(
        "model.boundary_condition.create",
        "Boundary Condition",
        Loads,
        "Supports",
        "Fixed, displacement, symmetry, frictionless or cylindrical support on a set or reference point, or a remote displacement",
        &["model.boundary_condition.edit", "model.boundary_condition.delete"],
    ).short("Support"),
    ready("model.boundary_condition.symmetry", "Symmetry Plane", Loads, "Supports", "A symmetry condition on the faces of a datum plane"),
    ready("model.boundary_condition.remote", "Remote Displacement", Loads, "Supports", "A point's translations and rotations imposed on a region"),
    ready_more(
        "model.load.create",
        "Load",
        Loads,
        "Loads",
        "Force, moment, pressure, traction, gravity or body force; hydrostatic pressure, bearing and remote loads; initial temperature and residual stress mapped from another analysis; the pressure and shear of a solved flow",
        &["model.load.edit", "model.load.delete", "model.load.from_fluid", "model.initial_field.map", "model.initial_field.delete"],
    ),
    // An entry of its own (its icon's id) running the create command, its form opening on the
    // tabular kind; beside the loads and boundary conditions it scales (#1587).
    Capability {
        more: &["model.amplitude.edit", "model.amplitude.delete", "model.amplitude.import_csv"],
        ..variant(
            "model.amplitude",
            "Amplitude",
            Loads,
            "Time histories",
            "A named time history (tabular, smooth step or periodic) that scales loads and prescribed displacements or temperatures in explicit and transient heat steps",
            "model.amplitude.create",
            r#"{"type": "tabular"}"#,
        )
    },
    ready_more(
        "model.fluid_domain.boundary",
        "Inlet & Outlet",
        Loads,
        "Flow",
        "Velocity inlets, pressure outlets, walls, moving and slip walls, symmetry planes, periodic faces; held temperatures, heat fluxes and adiabatic faces; conducting solids' temperature limits",
        &[
            "model.fluid_domain.thermal_boundary",
            "model.fluid_domain.limit",
            "model.fluid_domain.absorbing_layer",
            "model.fluid_domain.actuator_disk",
            "model.fluid_region.boundary",
            "model.fluid_region.check",
        ],
    ).short("Inlet / Outlet"),
    ready_more(
        "model.step.create",
        "Step",
        Steps,
        "Steps",
        "A static, buckling, frequency, dynamic, heat, magnetostatic or fluid step with its output",
        &["model.step.edit", "model.step.delete"],
    ),
    ready("model.step.activate", "Activate", Steps, "Steps", "Choose which loads and boundary conditions act in a step"),
    ready("model.activity", "Step Table", Steps, "Steps", "The step by load and boundary condition table").short("Table"),
    // Each procedure is a row of the Steps drop-down, its form preset to it; the Step form chooses
    // among them too, so they are not buttons of their own (#1586).
    variant(
        "model.step.nonlinear",
        "Nonlinear",
        Steps,
        "Steps",
        "A nonlinear static step: large deformation, increments and load paths",
        "model.step.create",
        r#"{"procedure": {"type": "nonlinear_static"}}"#,
    )
    .row_only(),
    variant(
        "model.step.explicit",
        "Explicit",
        Steps,
        "Steps",
        "An explicit dynamic step: impact and fast transients by central differences",
        "model.step.create",
        r#"{"procedure": {"type": "explicit_dynamic"}}"#,
    )
    .row_only(),
    variant(
        "model.step.heat",
        "Heat Transfer",
        Steps,
        "Steps",
        "A steady or transient heat transfer step",
        "model.step.create",
        r#"{"procedure": {"type": "heat_transfer"}}"#,
    ).short("Heat")
    .row_only(),
    variant(
        "model.step.implicit_dynamic",
        "Implicit Dynamic",
        Steps,
        "Steps",
        "A linear implicit dynamic step: the transient response to step loads by Newmark's average acceleration or HHT-α, with Rayleigh and dashpot damping",
        "model.step.create",
        r#"{"procedure": {"type": "implicit_dynamic"}}"#,
    )
    .row_only(),
    variant(
        "model.step.harmonic",
        "Harmonic",
        Steps,
        "Steps",
        "A steady-state harmonic step: the response to loads varying as F cos(ωt + φ) over a frequency sweep, with Rayleigh, structural and dashpot damping",
        "model.step.create",
        r#"{"procedure": {"type": "harmonic"}}"#,
    )
    .row_only(),
    variant(
        "model.step.cavity",
        "Cavity",
        Steps,
        "Steps",
        "The resonant modes of an electromagnetic cavity inside its conductors, with each mode's quality factor when a conductor has finite conductivity",
        "model.step.create",
        r#"{"procedure": {"type": "cavity"}}"#,
    )
    .row_only(),
    variant(
        "model.step.magnetostatic",
        "Magnetostatic",
        Steps,
        "Steps",
        "Linear 2D magnetostatics: nodal A_z, coil current, magnetization, B and Maxwell-stress force",
        "model.step.create",
        r#"{"procedure": {"type": "magnetostatic"}}"#,
    )
    .row_only(),
    soon("model.study.parameter", "Parameter Study", Steps, "Studies", "M22", "Run a model over a range of parameters"),
    soon("model.study.optimise", "Optimise", Steps, "Studies", "M22", "Optimise parameters against a goal"),
    ready_more(
        "solve.run",
        "Solve",
        Steps,
        "Run",
        "Solve every step in order and show the results; the drop-down lists every solver, each opening its form",
        &[
            "solve.static",
            "solve.nonlinear",
            "solve.buckle",
            "solve.heat",
            "solve.static.grid",
            "solve.frequency",
            "solve.harmonic",
            "solve.explicit",
            "solve.fluid",
            "solve.settings",
            "solve.outlet_reflection",
            "solve.psd",
            "solve.cavity",
            "solve.driven",
            "results.sparameters",
            "results.port_modes",
            "results.far_field",
            "solve.implicit_dynamic",
            "solve.magnetostatic",
        ],
    ),
    ready_more(
        "model.check",
        "Check Model",
        Steps,
        "Run",
        "Name every missing or bad definition before writing or solving",
        &["model.mass"],
    )
    .short("Check"),
    soon("solve.blast", "Blast & Impact", Steps, "Run", "M14", "EOS-driven fluids with fluid–structure contact (ALE or SPH)").row_only(),
    soon("solve.fsi", "Fluid–Structure", Steps, "Run", "M13", "Coupled fluid and structure solve").row_only(),
    ready_more("results.deformed", "Deformed", View, "Shape", "The deformed shape of a solved step, to scale", &["results.clear"]),
    ready("results.modes", "Mode Shapes", View, "Shape", "Mode shapes and frequencies of a frequency step").short("Modes"),
    ready_more(
        "results.animate",
        "Animate",
        View,
        "Shape",
        "Animate the deformed shape, a mode or an explicit step's frames",
        &["results.frame"],
    ),
    ready_more("results.contour", "Contours", View, "Fringes", "Contours of displacement and stress, with a legend", &["results.view.save"]),
    ready("results.beam.show", "Beam Diagrams", View, "Fringes", "Force and moment diagrams on the beams, and members coloured by them"),
    soon("results.cut", "Cut", View, "Fringes", "M9", "Section cuts through the model"),
    ready("results.slice", "Flow Slice", View, "Fringes", "A fluid step's velocity, pressure, temperature or vorticity on a slice"),
    ready("results.surface", "Flow on Surfaces", View, "Fringes", "Colour a fluid step's obstacles by a field"),
    soon("results.vectors", "Vectors", View, "Fringes", "M9", "Vector fields as arrows"),
    soon("results.isosurface", "Iso-surface", View, "Fringes", "M9", "Surfaces of constant value"),
    soon("results.envelope", "Envelope", View, "Fringes", "M9", "The largest and smallest values over steps and frames"),
    ready_more(
        "results.streamlines",
        "Streamlines",
        View,
        "Flow",
        "A fluid step's velocity, pressure or temperature on slices and obstacles, speed or temperature along streamlines, and signed wall heat per area",
        &[],
    ),
    soon("results.particles", "Particle Traces", View, "Flow", "M12", "Particles carried by a flow"),
    ready("results.xy", "XY Plot", Graphs, "Plots", "Plot a quantity against the load factor, time or mode").short("XY"),
    ready("results.path", "Path Plot", Graphs, "Plots", "Interpolate a solid nodal field along a reference-coordinate path, with CSV export").short("Path"),
    ready("solve.history", "Result Histories", Graphs, "Plots", "Time histories of a solved explicit step: energies, momentum, constraint and contact forces"),
    soon("results.frequency_response", "Frequency Response", Graphs, "Frequency", "M16", "Response against frequency"),
    soon("results.spectrum", "Spectrum", Graphs, "Frequency", "M16", "The frequency content of a response"),
    soon("results.psd_response", "PSD Response", Graphs, "Frequency", "M16", "Random vibration response over frequency"),
    soon("results.s_parameters", "S-Parameters", Graphs, "Frequency", "M19", "Scattering parameters over frequency"),
    soon("results.convergence", "Convergence", Graphs, "Studies", "M9", "Mesh convergence studies"),
    soon("results.mode_participation", "Mode Participation", Graphs, "Studies", "M16", "How much each mode contributes to a response"),
    ready_more(
        "solve.probe",
        "Probe",
        Evaluate,
        "Values",
        "Displacement, rotation, reaction and stress at nodes, element section forces, a mode shape, or an explicit field frame (or click the model)",
        &[],
    ),
    ready_more("results.reactions", "Reactions", Evaluate, "Values", "Reaction force and moment sums per set", &[]),
    ready("results.beam.diagram", "Beam Forces", Evaluate, "Values", "Axial, shear, torque and bending moments along beam members, with CSV export"),
    ready("results.beam.section", "Inspect Beam", Evaluate, "Values", "The stress over a beam's cross-section, at a cut that slides along the member"),
    ready("results.beam.stress", "Beam Stress", Evaluate, "Values", "Von Mises and normal stress in beam sections from all six section forces, with a yield safety factor"),
    soon("results.free_body", "Free Body", Evaluate, "Values", "M9", "Free-body forces across a cut"),
    ready("results.difference", "Difference", Evaluate, "Values", "A nodal field of one result less that of another, node by node: load cases or frames"),
    soon("results.extremes", "Max / Min", Evaluate, "Values", "M9", "The largest and smallest values of a field, located"),
    ready(
        "results.linearize",
        "Linearize",
        Evaluate,
        "Assess",
        "Membrane, bending and peak stresses along a path through a wall (ASME VIII-2 Annex 5-A)",
    ),
    soon("results.safety_factor", "Safety Factor", Evaluate, "Assess", "M9", "Safety factor against an allowable"),
    ready_more(
        "results.fatigue",
        "Fatigue",
        Evaluate,
        "Assess",
        "Stress-life fatigue of a linear static step: life, damage and safety factor under a cycled load or a rainflow-counted history",
        &["model.fatigue.set", "model.fatigue.delete"],
    ),
    soon("results.failure_criteria", "Failure Criteria", Evaluate, "Assess", "M18", "Failure indices of composite layups"),
    soon("results.buckling_factors", "Buckling Factors", Evaluate, "Assess", "M9", "Buckling load factors of a buckling step"),
    ready_more(
        "results.fluid.measure",
        "Fluid Measurements",
        Evaluate,
        "Flow",
        "Saved-frame face averages, flow, heat rates and pressure drop, with CSV",
        &[],
    ).short("Measure"),
    ready("results.fluid.energy", "Heat Balance", Evaluate, "Flow", "Heat in, out, into the walls and stored over a time window, with what is left over"),
    ready(
        "results.fluid.exchanger",
        "Heat Exchanger",
        Evaluate,
        "Flow",
        "A hot and a cold stream's duty, effectiveness, log-mean temperature difference and transfer units",
    ),
    ready(
        "results.fluid.forces",
        "Forces",
        Evaluate,
        "Flow",
        "A finite-volume step's wall forces: C_d and C_l over an averaging window, and the Strouhal number",
    ),
    soon("results.energy_balance", "Energy Balance", Evaluate, "Flow", "M9", "Energy balance of a transient step"),
    ready_more(
        "results.export.vtu",
        "Export VTU",
        Export,
        "Files",
        "Write a solved step as VTK unstructured grids for ParaView",
        &[],
    ).short("VTU"),
    ready("results.export.csv", "Export Results (CSV)", Export, "Files", "Write probe or reaction results as a CSV file"),
    ready(
        "results.openfoam",
        "OpenFOAM Results",
        Export,
        "Files",
        "Read the results of an OpenFOAM case written from a fluid step, as the step's results for viewing",
    ).short("OpenFOAM"),
    ready_more(
        "results.import.vtu",
        "Import VTU",
        Export,
        "Files",
        "Open an external result grid or PVD time series and keep it with the model",
        &["results.external.view"],
    ),
    ready("view.image.save", "Save Image", Export, "Media", "Write the view as a PNG image"),
    ready_more(
        "results.export.animation",
        "Export Animation",
        Export,
        "Media",
        "Draw a saved render picture by picture into a video",
        &["results.render.save","results.render.delete"],
    ),
    soon("results.report", "Report", Export, "Report", "M9", "A report of the model and its results"),
    soon("results.compare", "Compare Runs", Export, "Report", "M9", "Compare the results of two runs"),
    soon("results.library", "Results Library", Export, "Report", "M9", "Keep and reuse results"),
    // Renaming starts from a definition's item menu (Rename…); the search finds it here too.
    ready_more("model.info", "Model Info", Tools, "Model", "Node and element counts and the model summary", &["model.rename"]),
    // New starts from the File menu; the search finds it here too.
    ready_more("file.open", "Open Model", Tools, "File", "Open a .fc model", &["file.new"]),
    ready("file.sample", "Samples", Tools, "File", "Open a sample model, ready to solve"),
    ready("file.save", "Save", Tools, "File", "Save the model to its .fc file"),
    ready("file.save_as", "Save As", Tools, "File", "Save the model to a new .fc file"),
    ready_more(
        "file.recover",
        "Recover",
        Tools,
        "File",
        "Open a model autosaved by an app that crashed or closed with unsaved changes",
        &["file.recovery.list", "file.recovery.discard"],
    ),
    deck("deck.write.abaqus", "Abaqus Input", Tools, "File", "abaqus", "Write an Abaqus input file (.inp)").short("Abaqus"),
    deck("deck.write.nastran", "Nastran Deck", Tools, "File", "nastran", "Write Nastran bulk data (SOL 101, 103)").short("Nastran"),
    deck("deck.write.lsdyna", "LS-DYNA Deck", Tools, "File", "lsdyna", "Write an LS-DYNA keyword file").short("LS-DYNA"),
    ready(
        "deck.openfoam",
        "OpenFOAM Case",
        Tools,
        "File",
        "Write a fluid step as an OpenFOAM case directory, for running it in OpenFOAM (snappyHexMesh, pimpleFoam or, for a gas, rhoCentralFoam, an Allrun script)",
    ).short("OpenFOAM"),
    ready(
        "deck.read",
        "Read Deck",
        Tools,
        "File",
        "Read an Abaqus input deck's model data and the current writer's linear history: mesh, sets, materials, sections, static/frequency/buckling steps, boundary conditions and concentrated loads; unread keywords are listed, not kept",
    ),
    ready("mesh.export.stl", "Export STL", Tools, "File", "Write the mesh's outer surface (or a set's faces) as binary STL"),
    ready("mesh.export.vol", "Export Netgen Mesh", Tools, "File", "Write a linear 2D or 3D mesh with named regions and boundaries as Netgen VOL"),
    ready("model.units", "Units", Tools, "File", "The units the model is shown and typed in"),
    // Hide, show and isolate act on the browser's items, from their eyes and item menus; saved
    // views are also saved and shown from the Results panel's Views row. The 3D mouse settings
    // are Settings › 3D Mouse in the app; the search finds them here too.
    Capability {
        more: &[
            "view.save",
            "view.restore",
            "view.delete",
            "view.list",
            "view.spacemouse.settings",
            "view.spacemouse.set",
            "view.spacemouse.button.set",
            "view.spacemouse.driver.status",
        ],
        ..covering(
            "view.show_all",
            "Show All",
            Tools,
            "View",
            "Show every item hidden in the viewport (hide, show and isolate items, or draw a body's mesh as wireframe, from the browser)",
            &["view.hide", "view.show", "view.isolate", "view.wireframe"],
        )
    },
    ready_more(
        "view.section",
        "Section View",
        Tools,
        "View",
        "Cut the model by a plane and close the cut: the mesh sliced with its field on the plane, the design's bodies capped in their colours",
        &["view.style"],
    ),
    soon("results.display_group", "Display Group", Tools, "View", "M9", "Show and hide parts of the model"),
    covering("edit.undo", "Undo", Tools, "History", "Undo the last command that changed the model", &["edit.journal.step", "edit.roll"]),
    ready("edit.redo", "Redo", Tools, "History", "Redo the command undone last"),
    ready_more(
        "diagnostics.bug_report",
        "Report a Bug",
        Tools,
        "Help",
        "Draft a GitHub bug report with the version, the OS and the last error; you review it, and nothing is sent until you submit it",
        &["diagnostics.crash_reports", "diagnostics.crash_report", "diagnostics.crash_reports.delete", "app.update.check", "app.version"],
    ),
];

/// Registered commands no entry claims, so neither the ribbon nor the command search lists them:
/// the command line, scripts, the control channel and MCP still run them. The crash test is a
/// developer's check of crash reporting, refused without `FIELDCRAFT_CRASH_TEST=1` and a crash
/// with it (docs/crash-reports.md).
pub static UNLISTED: &[&str] = &["diagnostics.crash_test"];

/// The catalogue entry with this id.
pub fn find(id: &str) -> Option<&'static Capability> {
    CATALOGUE.iter().find(|c| c.id == id)
}

/// The entry that claims a command: the one running it, else the one listing it among its
/// related commands or covering it. Every registered command has one (a test checks it).
pub fn entry_of(command: &str) -> Option<&'static Capability> {
    CATALOGUE
        .iter()
        .find(|c| c.command() == Some(command))
        .or_else(|| CATALOGUE.iter().find(|c| c.more.contains(&command) || c.covers.contains(&command)))
}

/// The tab the ribbon follows to when `command` has run from anywhere but the ribbon (a script,
/// the control channel, MCP, the command search, the browser), as a person's click on that tab
/// would: its entry's tab. `None` for commands on the Tools tab (files, history, the model
/// summary: on every workspace and no stage of an analysis) and for unknown commands. A ribbon
/// click runs a command of the tab shown, so it never moves the ribbon (a test checks it).
pub fn stage_tab(command: &str) -> Option<Tab> {
    entry_of(command).map(|c| c.tab).filter(|t| *t != Tab::Tools)
}

/// The icon of a step of procedure `kind` (its `type`, `"explicit_dynamic"`): the entry that
/// presets the Step form to it, else the Step entry's (a static, frequency or buckling step).
pub fn procedure_icon(kind: &str) -> &'static str {
    // The step variants by their procedure's type, read from the presets once: the browser asks
    // for every step row on every frame.
    static BY_TYPE: std::sync::OnceLock<std::collections::BTreeMap<String, &'static str>> = std::sync::OnceLock::new();
    let by_type = BY_TYPE.get_or_init(|| {
        let mut map = std::collections::BTreeMap::new();
        for c in CATALOGUE.iter().filter(|c| matches!(c.status, Status::Variant { command: "model.step.create", .. })) {
            if let Some(t) = c.preset().pointer("/procedure/type").and_then(serde_json::Value::as_str) {
                map.entry(t.to_string()).or_insert(c.id);
            }
        }
        map
    });
    by_type.get(kind).copied().unwrap_or("model.step.create")
}

/// The entries of a tab (one run of the catalogue).
pub fn tab_entries(tab: Tab) -> &'static [Capability] {
    let start = CATALOGUE.iter().position(|c| c.tab == tab).unwrap_or(CATALOGUE.len());
    let rest = CATALOGUE.get(start..).unwrap_or_default();
    rest.get(..rest.iter().take_while(|c| c.tab == tab).count()).unwrap_or_default()
}

/// The panels of a tab in order, each the run of its entries (never empty).
pub fn panels(tab: Tab) -> impl Iterator<Item = &'static [Capability]> {
    tab_entries(tab).chunk_by(|a, b| a.panel == b.panel)
}

/// `docs/features.md`: every capability by tab and panel, ready or coming soon.
pub fn features_page() -> String {
    let mut md = String::from(
        "# Features\n\n\
         Generated from the capability catalogue (`crates/engine/src/catalogue.rs`) by\n\
         `cargo run -p fieldcraft-cli -- features > docs/features.md`; a test fails when it is out of date.\n\
         Every entry is a toolbar button. **Ready** entries run their command; **coming soon** entries are\n\
         shown greyed with the roadmap milestone that brings them (ROADMAP.md). Scripts, the command line,\n\
         the control channel and AI agents over MCP (docs/mcp.md) run the same commands.\n",
    );
    for tab in Tab::ALL {
        let _ = write!(md, "\n## {}\n\n| Panel | Capability | Status | Command |\n|---|---|---|---|\n", tab.label());
        for c in tab_entries(tab) {
            let status = c.milestone().map_or_else(|| "ready".to_string(), |m| format!("coming soon ({m})"));
            let preset = c.preset();
            let main =
                c.command().map(|id| if preset.as_object().is_some_and(|o| !o.is_empty()) { format!("`{id} {preset}`") } else { format!("`{id}`") });
            let commands: Vec<String> =
                main.into_iter().chain(c.more.iter().map(|id| format!("`{id}`"))).chain(c.covers.iter().map(|id| format!("(`{id}`)"))).collect();
            let _ = writeln!(md, "| {} | {} — {} | {status} | {} |", c.panel, c.label, c.tip, commands.join(", "));
        }
    }
    md
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{commands, find_command};

    /// The roadmap's milestones, M1 to M27.
    const MILESTONES: u32 = 27;

    #[test]
    fn every_tab_is_on_a_workspace_and_every_command_has_an_entry() {
        for tab in Tab::ALL {
            assert!(Workspace::ALL.iter().any(|w| w.tabs().contains(&tab)), "{tab:?} is on no workspace");
        }
        assert!(Workspace::ALL.iter().all(|w| w.tabs().contains(&Tab::Tools)));
        assert!(Workspace::ALL.iter().all(|w| find(w.icon()).is_some()));
        assert_eq!(Workspace::showing(Tab::View, Workspace::Mesh), Workspace::Results);
        assert_eq!(Workspace::showing(Tab::Tools, Workspace::Model), Workspace::Model);
        for c in commands() {
            assert!(entry_of(c.id).is_some() || UNLISTED.contains(&c.id), "{} has no catalogue entry", c.id);
        }
        assert_eq!(entry_of("model.material.edit").map(|c| c.id), Some("model.material.create"));
        for tab in Tab::ALL {
            assert_eq!(serde_json::to_value(tab).ok().and_then(|v| v.as_str().map(str::to_string)).as_deref(), Some(tab.id()));
        }
    }

    /// Each command has one place in the ribbon: no two menu rows (an entry or a drop-down row)
    /// run the same command with the same preset, and a command an entry's form covers is no row.
    #[test]
    fn no_command_appears_twice_across_ribbon_menus() {
        let mut rows: Vec<String> = Vec::new();
        for c in CATALOGUE {
            let entry = c.command().map(|id| format!("{id} {}", c.preset()));
            for row in entry.into_iter().chain(c.more.iter().map(|id| format!("{id} {{}}"))) {
                assert!(!rows.contains(&row), "{}: `{row}` is in the ribbon twice", c.id);
                rows.push(row);
            }
        }
        for c in CATALOGUE {
            for m in c.covers {
                assert!(!rows.iter().any(|r| r.split(' ').next() == Some(m)), "{}: `{m}` is covered by its form and also a ribbon row", c.id);
            }
        }
    }

    #[test]
    fn the_ribbon_follows_each_command_to_its_stage() {
        assert_eq!(stage_tab("mesh.hex.sweep"), Some(Tab::Mesh));
        assert_eq!(stage_tab("model.material.create"), Some(Tab::Materials));
        assert_eq!(stage_tab("model.material.edit"), Some(Tab::Materials));
        assert_eq!(stage_tab("model.load.create"), Some(Tab::Loads));
        // Amplitudes sit beside the loads and boundary conditions they scale (#1587).
        assert_eq!(stage_tab("model.amplitude.create"), Some(Tab::Loads));
        assert_eq!(stage_tab("solve.static"), Some(Tab::Steps));
        assert_eq!(stage_tab("results.contour"), Some(Tab::View));
        assert_eq!(stage_tab("edit.undo"), None);
        assert_eq!(stage_tab("file.save"), None);
        assert_eq!(stage_tab("model.info"), None);
        assert_eq!(stage_tab("no.such"), None);
        // A ribbon click (an entry's command, or one of its drop-down's) stays on the tab shown.
        for c in CATALOGUE {
            for command in c.command().into_iter().chain(c.more.iter().copied()).chain(c.covers.iter().copied()) {
                assert!(stage_tab(command).is_none_or(|t| t == c.tab), "{}: `{command}` would move the ribbon from {:?}", c.id, c.tab);
            }
        }
    }

    #[test]
    fn every_command_is_claimed_and_every_ready_entry_runs_a_command() {
        let mut claimed: Vec<&str> = Vec::new();
        for c in CATALOGUE {
            if let Some(command) = c.command() {
                assert!(find_command(command).is_some(), "{}: `{command}` is not a registered command", c.id);
                claimed.push(command);
            } else {
                assert!(c.more.is_empty() && c.covers.is_empty(), "{}: a planned entry has no commands", c.id);
            }
            for m in c.more.iter().chain(c.covers) {
                assert!(find_command(m).is_some(), "{}: `{m}` is not a registered command", c.id);
                claimed.push(m);
            }
        }
        claimed.extend(UNLISTED);
        for spec in commands() {
            let n = claimed.iter().filter(|c| **c == spec.id).count();
            assert!(n >= 1, "command `{}` has no catalogue entry (a ready entry or an entry's `more`) and is not UNLISTED", spec.id);
        }
    }

    /// Deck entries follow the writers: one entry per format, ready exactly when its writer is in
    /// `fieldcraft_decks::FORMATS`, running `deck.write` with its format.
    #[test]
    fn deck_entries_follow_the_writers() {
        let decks: Vec<(&Capability, &str)> =
            CATALOGUE.iter().filter_map(|c| if let Status::Deck { format, .. } = c.status { Some((c, format)) } else { None }).collect();
        for f in fieldcraft_decks::FORMATS {
            assert!(decks.iter().any(|(_, name)| *name == f.name), "deck format `{}` has no catalogue entry", f.name);
        }
        for (c, format) in decks {
            let written = fieldcraft_decks::format(format).is_some();
            assert_eq!(c.command(), written.then_some("deck.write"), "{}", c.id);
            assert_eq!(c.milestone().is_none(), written, "{}", c.id);
            assert_eq!(c.preset(), serde_json::json!({"format": format}));
        }
        assert_eq!(find("deck.write.abaqus").and_then(Capability::command), Some("deck.write"));
    }

    #[test]
    fn entries_are_well_formed() {
        let mut ids: Vec<&str> = CATALOGUE.iter().map(|c| c.id).collect();
        for c in CATALOGUE {
            assert!(c.id.split('.').count() >= 2 && c.id.chars().all(|ch| ch.is_ascii_lowercase() || ch == '.' || ch == '_'), "{}", c.id);
            assert!(!c.label.is_empty() && !c.panel.is_empty() && !c.tip.is_empty(), "{}", c.id);
            if let Some(m) = c.milestone() {
                assert!(m.strip_prefix('M').is_some_and(|n| n.parse::<u32>().is_ok_and(|n| (1..=MILESTONES).contains(&n))), "{}: {m}", c.id);
            }
        }
        ids.sort_unstable();
        let n = ids.len();
        ids.dedup();
        assert_eq!(ids.len(), n, "catalogue ids are unique");
        // Tabs are runs in Tab::ALL order, and each panel is one run within its tab.
        let total: usize = Tab::ALL.iter().map(|t| tab_entries(*t).len()).sum();
        assert_eq!(total, CATALOGUE.len(), "every tab's entries are together, in Tab::ALL order");
        let order: Vec<Tab> =
            CATALOGUE.iter().map(|c| c.tab).collect::<Vec<_>>().chunk_by(|a, b| a == b).filter_map(|r| r.first().copied()).collect();
        assert_eq!(order, Tab::ALL);
        for tab in Tab::ALL {
            let names: Vec<&str> = panels(tab).filter_map(|p| p.first().map(|c| c.panel)).collect();
            assert!(!names.is_empty(), "{tab:?} has no entries");
            assert!(names.iter().enumerate().all(|(i, n)| !names[..i].contains(n)), "{tab:?}: a panel's entries are together: {names:?}");
        }
    }

    /// A1-07: the material and step variants that run today are ready entries opening their
    /// command's form preset to that variant; the form as it starts (the schema's defaults, a
    /// name and what the variant needs typed) runs.
    #[test]
    fn variant_entries_open_their_command_preset_to_that_variant() {
        let elastic = serde_json::json!({"type": "isotropic", "young": 1000, "poisson": 0.3});
        let cases = [
            ("model.material.hyperelastic", "model.material.create", "hyperelastic", serde_json::json!({"elastic": elastic})),
            // The thermal group starts empty: one property is typed in it.
            ("model.material.thermal", "model.material.create", "thermal", serde_json::json!({"elastic": elastic, "thermal": {"conductivity": 50}})),
            // The electromagnetic group starts at εᵣ = μᵣ = 1, with no elastic constants.
            ("model.material.electromagnetic", "model.material.create", "electromagnetic", serde_json::json!({})),
            ("model.step.nonlinear", "model.step.create", "procedure", serde_json::json!({})),
            // An explicit step's end time is typed.
            ("model.step.explicit", "model.step.create", "procedure", serde_json::json!({"procedure": {"end_time": 0.001}})),
            ("model.step.heat", "model.step.create", "procedure", serde_json::json!({})),
            // A harmonic step's frequencies are typed.
            ("model.step.harmonic", "model.step.create", "procedure", serde_json::json!({"procedure": {"start_hz": 10, "stop_hz": 10}})),
            ("model.step.magnetostatic", "model.step.create", "procedure", serde_json::json!({})),
        ];
        for (id, command, key, typed) in cases {
            let c = find(id).unwrap_or_else(|| panic!("{id} is in the catalogue"));
            assert_eq!(c.command(), Some(command), "{id}");
            assert_eq!(c.milestone(), None, "{id} is ready");
            let preset = c.preset();
            assert!(preset.get(key).is_some(), "{id}: preset {preset} sets `{key}`");
            let spec = find_command(command).unwrap();
            let mut params = crate::schema::prefill(spec.form.unwrap_or_default(), &preset);
            let o = params.as_object_mut().unwrap();
            o.insert("name".into(), serde_json::json!("It"));
            // What is typed goes into the form's objects, the preset's variant kept.
            for (k, v) in typed.as_object().cloned().unwrap_or_default() {
                match (o.get_mut(&k).and_then(serde_json::Value::as_object_mut), v) {
                    (Some(inner), serde_json::Value::Object(v)) => inner.extend(v),
                    (_, v) => {
                        o.insert(k, v);
                    }
                }
            }
            let mut s = crate::Session::default();
            s.execute(command, &params).unwrap_or_else(|e| panic!("{id}: {params} runs: {e}"));
        }
        // Quad-dominant is the surface mesher's fast method with triangles allowed (field-aligned
        // stays a choice in its form).
        let quad_dominant = find("mesh.shell.quad_dominant").unwrap();
        assert_eq!((quad_dominant.command(), quad_dominant.milestone()), (Some("mesh.shell"), None));
        assert_eq!(quad_dominant.preset(), serde_json::json!({"kind": "quad4", "method": "fast", "allow_triangles": true}));
        let tag = |id: &str| find(id).map(|c| c.preset()["procedure"]["type"].clone());
        assert_eq!(tag("model.step.nonlinear"), Some(serde_json::json!("nonlinear_static")));
        assert_eq!(tag("model.step.explicit"), Some(serde_json::json!("explicit_dynamic")));
        assert_eq!(tag("model.step.heat"), Some(serde_json::json!("heat_transfer")));
        assert_eq!(tag("model.step.harmonic"), Some(serde_json::json!("harmonic")));
        assert_eq!(tag("model.step.magnetostatic"), Some(serde_json::json!("magnetostatic")));
        // A step's icon follows its procedure (#1586).
        assert_eq!(procedure_icon("explicit_dynamic"), "model.step.explicit");
        assert_eq!(procedure_icon("implicit_dynamic"), "model.step.implicit_dynamic");
        assert_eq!(procedure_icon("static"), "model.step.create");
        assert_eq!(procedure_icon("no_such"), "model.step.create");
        // The procedures are rows of the Steps drop-down, not buttons.
        let steps: Vec<&Capability> = tab_entries(Tab::Steps).iter().filter(|c| c.panel == "Steps").collect();
        assert!(steps.iter().filter(|c| matches!(c.status, Status::Variant { command: "model.step.create", .. })).all(|c| c.row_only));
        assert!(!tab_entries(Tab::Steps).iter().any(|c| c.panel == "Procedures"));
        // Every preset is an object that parses (it is JSON text in the table).
        for c in CATALOGUE {
            if let Status::Variant { preset, .. } = c.status {
                assert!(serde_json::from_str::<serde_json::Value>(preset).is_ok_and(|v| v.as_object().is_some_and(|o| !o.is_empty())), "{}", c.id);
            }
        }
    }

    /// Sweep Hex and Revolve Hex open the Hex form on their method; `mesh.hex.sweep` stays for
    /// scripts, claimed by the Hex entry.
    #[test]
    fn sweep_and_revolve_open_the_hex_form_on_their_method() {
        for (id, method) in [("mesh.hex.sweep", "sweep"), ("mesh.hex.revolve", "revolve")] {
            let c = find(id).unwrap();
            assert_eq!((c.command(), c.preset()["method"].as_str()), (Some("mesh.hex.generate"), Some(method)), "{id}");
        }
        assert_eq!(entry_of("mesh.hex.sweep").map(|c| c.id), Some("mesh.hex.generate"));
    }

    /// A1-04, A1-05: Defeature's proposal list and the saved views' list and delete are rows of
    /// a drop-down, not only reachable from the command search.
    #[test]
    fn proposal_and_saved_view_commands_are_ribbon_rows() {
        assert!(find("geometry.defeature").is_some_and(|c| c.more.contains(&"geometry.defeature.propose")));
        let views = find("view.show_all").map(|c| c.more).unwrap_or_default();
        for id in ["view.save", "view.restore", "view.delete", "view.list"] {
            assert!(views.contains(&id), "{id} is a row of Show All's drop-down");
        }
    }

    /// A1-14: the crash test (refused without FIELDCRAFT_CRASH_TEST=1, a crash with it) is no
    /// ribbon row and no search hit; the command line and scripts still run it.
    #[test]
    fn the_crash_test_is_listed_nowhere() {
        assert!(UNLISTED.contains(&"diagnostics.crash_test"));
        assert!(entry_of("diagnostics.crash_test").is_none());
        for c in CATALOGUE {
            for m in c.more.iter().chain(c.covers) {
                assert!(!UNLISTED.contains(m), "{}: `{m}` is unlisted", c.id);
            }
        }
        for id in UNLISTED {
            assert!(find_command(id).is_some(), "{id} is a registered command");
        }
    }

    /// The ribbon is grouped as the design draws it: placements, and a short button label with the full name in the tooltip.
    #[test]
    fn ribbon_follows_the_design() {
        for (id, tab, panel) in [
            ("mesh.quality", Tab::Mesh, "Check"),
            ("mesh.check.duplicates", Tab::Mesh, "Check"),
            ("model.set.create", Tab::Geometry, "Regions"),
            ("results.export.csv", Tab::Export, "Files"),
            ("solve.run", Tab::Steps, "Run"),
            ("model.check", Tab::Steps, "Run"),
        ] {
            let c = find(id).unwrap();
            assert_eq!((c.tab, c.panel), (tab, panel), "{id}");
        }
        assert!(find("solve.run").is_some_and(|c| c.more.contains(&"solve.static")));
        assert!(entry_of("solve.static").is_some_and(|c| c.id == "solve.run"));
        assert_eq!(Workspace::Results.tabs(), &[Tab::View, Tab::Graphs, Tab::Evaluate, Tab::Export, Tab::Tools]);
        let hex = find("mesh.hex.generate").unwrap();
        assert_eq!(hex.button_label(), "Hex");
        assert!(hex.tooltip().starts_with("Hex Mesh"));
    }

    #[test]
    fn features_page_is_current() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/features.md");
        let committed = std::fs::read_to_string(&path).unwrap_or_default().replace("\r\n", "\n");
        assert!(committed == features_page(), "docs/features.md is out of date: run `cargo run -p fieldcraft-cli -- features > docs/features.md`");
    }
}
