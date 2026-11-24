# Features

Generated from the capability catalogue (`crates/engine/src/catalogue.rs`) by
`cargo run -p fieldcraft-cli -- features > docs/features.md`; a test fails when it is out of date.
Every entry is a toolbar button. **Ready** entries run their command; **coming soon** entries are
shown greyed with the roadmap milestone that brings them (ROADMAP.md). Scripts, the command line,
the control channel and AI agents over MCP (docs/mcp.md) run the same commands.

126 ready, 23 coming soon.

## Geometry

| Panel | Capability | Status | Command |
|---|---|---|---|
| Import | Open Design — Open a SolidCraft design or CAD file (STEP, IGES, FreeCAD, Rhino) with named faces and placed bodies | ready | `geometry.open` |
| Import | Triangle Mesh — Read a triangle surface (3MF, STL, OBJ, PLY, glTF) | ready | `geometry.import.mesh` |
| Export | Export Named STEP — Write placed CAD bodies and named geometry sets to a flat STEP file | ready | `geometry.export.step` |
| Inspect | Bodies — List the open design's bodies, volumes and named faces, edges and vertices | ready | `geometry.bodies`, `geometry.centre`, `geometry.features` |
| Inspect | Tessellate — Tessellate a body into a face-tagged boundary surface | ready | `geometry.tessellate` |
| Inspect | Check Geometry — Short edges, small and sliver faces and near faces against the element size, located | ready | `geometry.check` |
| Inspect | Check Surface — Weld, closed, manifold, orientation and self-intersection checks; feature edges | ready | `mesh.surface.check` |
| Prepare | Datum Plane — A datum plane: principal plane and offset, three points or datum points, point and normal, normal to an axis | ready | `geometry.datum`, (`geometry.datum.edit`), (`geometry.datum.delete`), (`geometry.datum.suppress`) |
| Prepare | Datum Axis — A datum axis: principal axis, two points or datum points, point and direction | ready | `geometry.datum.axis`, (`geometry.datum.axis.edit`) |
| Prepare | Datum Point — A datum point: coordinates, a mesh vertex, along an edge, a face's centre, an axis through a plane | ready | `geometry.datum.point`, (`geometry.datum.point.edit`) |
| Prepare | Partition — Cut bodies into cells by a datum plane; the two faces of each cut are paired by name | ready | `geometry.partition`, (`geometry.partition.delete`), (`geometry.partition.suppress`) |
| Prepare | Merge Faces — Mesh adjacent faces as one (virtual topology): a fillet in pieces, a face split by an imprint; the B-rep is unchanged | ready | `geometry.faces.merge`, (`geometry.faces.merge.delete`) |
| Prepare | Absorb Faces — Absorb tiny and sliver faces into a neighbour for meshing, one picked or every one Check Geometry found | ready | `geometry.face.absorb` |
| Prepare | Split Face — Split a face along a datum plane for meshing only: two faces on its surface, the cut an edge between them | ready | `geometry.face.split`, (`geometry.face.split.delete`) |
| Prepare | Defeature — Take small holes, fillets, chamfers and bosses out for meshing, from a proposal list with each one on or off | ready | `geometry.defeature`, `geometry.defeature.propose`, (`geometry.defeature.delete`) |
| Prepare | Stitch — Close an imported surface's gaps under a tolerance: open points welded, T-junctions split | ready | `geometry.stitch`, (`geometry.stitch.delete`) |
| Prepare | Midsurface — Extract midsurfaces of thin parts for shell meshes | coming soon (M8) |  |

## Mesh

| Panel | Capability | Status | Command |
|---|---|---|---|
| Size | Global Size — One element size for the whole part | coming soon (M2) |  |
| Size | Seed Edges — Element counts or sizes per design edge, or on every edge of a face, with bias and an exact, minimum or free constraint; the meshers honour them | ready | `mesh.seed.edge`, `mesh.seed.face`, `mesh.seed.clear`, `mesh.seed.list` |
| Size | Local Size — Element size on faces or bodies, in a box or in a sphere, growing away at a set rate; every mesher honours it | ready | `mesh.size.set`, `mesh.size.growth`, `mesh.size.clear`, `mesh.size.list` |
| Size | Curvature — Refine by curvature and proximity | coming soon (M2) |  |
| Tet | Tet Mesh — Quality tet4 or tet10 mesh of a body to a size: refined, smoothed and improved, boundary on the B-rep faces, faces tagged | ready | `mesh.tet.generate` |
| Tet | Quadratic — Second-order elements with mid-side nodes on the geometry | coming soon (M2) |  |
| Tet | Delaunay Points — Delaunay tetrahedralization of a point list (debugging aid) | ready | `mesh.delaunay.points` |
| 2D | 2D Mesh — Quad or triangle mesh of a planar face or polygon in the XY plane for plane stress, plane strain and axisymmetric models; edges tagged | ready | `mesh.planar` |
| 2D | Shell Mesh — Triangle or quadrilateral shell mesh of surface bodies (midsurfaces) or a solid's skin to a size: conforming where bodies share an edge, faces and edges tagged | ready | `mesh.shell` |
| Structured Hex | Quad Faces — All-quad meshes of faces on shared edge nodes | coming soon (M5) |  |
| Structured Hex | Hex Mesh — Structured hex mesh of a body: automatic, or extruded, swept, revolved or mapped (the Method drop-down) | ready | `mesh.hex.generate`, (`mesh.hex.sweep`), (`mesh.hex.mapped`) |
| Structured Hex | Partitioned Mesh — One mesh of a partitioned part, a method per cell (hex, tet, or all hex as conforming blocks); cells joined across partitions, tet cells to hex cells through conforming pyramids | ready | `mesh.cells`, (`mesh.hex.blocks`) |
| Structured Hex | Extrude to Surface — Hex layers from a meshed, planar or curved section up to a curved target surface, following the side faces | ready | `mesh.hex.extrude` |
| Structured Hex | Mesh Plan — A hex-meshing plan from the features that built a body (sweeps, blocks, O-grids, layers, imprints, copies); saved, editable, applied with the structured meshers | ready | `mesh.plan`, `mesh.plan.apply`, `mesh.plan.delete` |
| Structured Hex | Mesh Block — A mapped block of hex, wedge or quad elements between corner points; projection blocking (a block topology projected onto the part) | ready | `mesh.block`, `mesh.hex.project` |
| Structured Hex | Decompose — Find sweepable and mappable regions of 3D parts (extruded cross-sections are already cut into blocks by Hex Mesh) | coming soon (M5) |  |
| Automatic Hex | Octree Hex — Unstructured all-hex mesh of any part: adaptive grid, boundary layers on every sharp edge, untangled and proven valid | ready | `mesh.hex.octree` |
| Automatic Hex | Hex-Dominant — Hex-dominant mesh by recombining tets | coming soon (M6) |  |
| Automatic Hex | Polycube — Polycube hex mesh of blocky parts | coming soon (M6) |  |
| Improve | Smooth — Smooth node positions, keeping every element valid | coming soon (M6) |  |
| Improve | Untangle — Repair inverted elements | coming soon (M6) |  |
| Improve | Layers — Boundary padding and layers through thin walls | coming soon (M6) |  |
| Improve | Relax Nodes — Relax the nodes inside a sphere to fix spikes and slivers; surface nodes slide on the geometry; kept as a field to apply again after a remesh | ready | `mesh.node.relax`, `mesh.node.relax.apply`, `mesh.node.relax.delete` |
| Improve | Move Nodes — Drag nodes of the mesh, the nodes round them following by a falloff or harmonically, on the geometry; the original drawn as a ghost and the elements coloured by how their quality changes | ready | `mesh.node.move` |
| Edit | Node — Add a node | ready | `mesh.node.add`, `mesh.node.remove` |
| Edit | Straight Member — Mesh a straight member between two nodes | ready | `mesh.member.create` |
| Edit | Element — Add an element on existing nodes | ready | `mesh.element.add`, `mesh.element.remove`, `mesh.clear` |
| Edit | Mirror Mesh — Mirror a body's mesh across a plane, joined on the plane (mesh half a symmetric part) | ready | `mesh.mirror` |
| Edit | Merge Nodes — Merge coincident nodes, keeping sets, loads and boundary conditions on the survivors; check for duplicates and cracks, renumber | ready | `mesh.node.merge`, `mesh.check.duplicates`, `mesh.renumber` |
| Edit | Remesh Region — Remesh a region in place; split and collapse elements | coming soon (M6) |  |
| Edit | Orphan Mesh — Import a mesh without geometry (Gmsh MSH 4.1) | ready | `mesh.import.orphan` |
| Verify | Quality — Quality metrics and the certified validity check, failing elements listed | ready | `mesh.quality` |
| Verify | Mark Bad Elements — Mark the elements below quality limits as a set, located and drawn in the marker colour | ready | `mesh.quality.mark` |
| Verify | Verify Set — Quality metrics and the certified validity check of one set's elements, the worst listed | ready | `mesh.verify` |
| Verify | Tag Geometry — Tag elements, faces, edges and nodes with the geometry they mesh | ready | `mesh.tag`, `mesh.tag.clear` |
| Export | Export STL — Write the mesh's outer surface (or a set's faces) as binary STL | ready | `mesh.export.stl` |
| Export | Export Netgen Mesh — Write a linear 2D or 3D mesh with named regions and boundaries as Netgen VOL | ready | `mesh.export.vol` |

## Properties

| Panel | Capability | Status | Command |
|---|---|---|---|
| Materials | Material — Elastic (isotropic, orthotropic) material with density; neo-Hookean hyperelasticity for nonlinear steps; Tait PVT behaviour; latent heat for a fluid that melts and freezes | ready | `model.material.create`, `model.material.edit`, `model.material.delete`, `model.material.pvt`, `model.material.specific_volume`, `model.material.phase_change`, `model.material.library.add`, `model.material.library.list` |
| Materials | Material strength — Explicit yield and ultimate tensile strengths | ready | `model.material.strength` |
| Materials | Plasticity — Von Mises plasticity: bilinear, hardening table or Johnson–Cook | ready | `model.material.plasticity` |
| Materials | Fatigue Data — Stress-life (S-N) data: a Basquin or tabulated curve, endurance limit and strengths, for fatigue post-processing | ready | `model.material.fatigue` |
| Materials | Hyperelastic — A rubber-like material for nonlinear steps: neo-Hookean, Mooney–Rivlin or Yeoh on the isotropic constants | ready | `model.material.create {"hyperelastic":{"type":"neo_hookean"}}` |
| Materials | Damage — Johnson–Cook damage and element erosion | ready | `model.material.damage` |
| Materials | Thermal — A material with conductivity, specific heat and expansion, for heat transfer and thermal stress | ready | `model.material.create {"thermal":{}}` |
| Materials | Electromagnetic — A material's relative permittivity, permeability and in-plane magnetization, for cavity and magnetostatic steps | ready | `model.material.create {"elastic":null,"electromagnetic":{}}` |
| Materials | Equation of State — Polynomial, ideal gas, Mie–Grüneisen, JWL and tabulated equations of state | coming soon (M11) |  |
| Sections | Section — Solid, shell, beam, rod, 2D (plane stress, plane strain, axisymmetric) or axisymmetric shell section assigned to a set, with its element formulation | ready | `model.section.create`, `model.section.edit`, `model.section.delete` |
| Sections | Section Properties — A beam section's area, second moments, principal axes, torsion constant, shear centre and warping constant, computed from its outline | ready | `model.section.compute` |
| Sections | Composite — Composite layups and continuum shells | coming soon (M8) |  |
| Sections | Orientation — Material orientations | coming soon (M8) |  |
| Sets | Set — A set of nodes, elements and faces, or of named geometry that survives remeshing | ready | `model.set.create`, `model.set.edit`, `model.set.delete`, `model.set.resolve` |
| Model | Units — The units the model is shown and typed in | ready | `model.units` |

## Assembly

| Panel | Capability | Status | Command |
|---|---|---|---|
| Instances | Instances — Part instances placed from SolidCraft occurrences | ready | `assembly.instance`, `assembly.instance.set` |

## Steps

| Panel | Capability | Status | Command |
|---|---|---|---|
| Steps | Step — A linear or nonlinear static, frequency, heat or explicit step with its output | ready | `model.step.create`, `model.step.edit`, `model.step.delete` |
| Steps | Activate — Choose which loads and boundary conditions act in a step | ready | `model.step.activate` |
| Steps | Step Table — The step by load and boundary condition table | ready | `model.activity` |
| Procedures | Amplitude — A named time history (tabular, smooth step or periodic) that scales loads and prescribed displacements or temperatures in explicit and transient heat steps | ready | `model.amplitude.create {"type":"tabular"}`, `model.amplitude.edit`, `model.amplitude.delete` |
| Procedures | Nonlinear — A nonlinear static step: large deformation, increments and load paths | ready | `model.step.create {"procedure":{"type":"nonlinear_static"}}` |
| Procedures | Explicit — An explicit dynamic step: impact and fast transients by central differences | ready | `model.step.create {"procedure":{"type":"explicit_dynamic"}}` |
| Procedures | Implicit Dynamic — A linear implicit dynamic step: the transient response to step loads by Newmark's average acceleration or HHT-α, with Rayleigh and dashpot damping | ready | `model.step.create {"procedure":{"type":"implicit_dynamic"}}` |
| Procedures | Cavity — The resonant modes of an electromagnetic cavity inside its conductors, with each mode's quality factor when a conductor has finite conductivity | ready | `model.step.create {"procedure":{"type":"cavity"}}` |
| Procedures | Harmonic — A steady-state harmonic step: the response to loads varying as F cos(ωt + φ) over a frequency sweep, with Rayleigh, structural and dashpot damping | ready | `model.step.create {"procedure":{"type":"harmonic"}}` |
| Procedures | Heat Transfer — A steady or transient heat transfer step | ready | `model.step.create {"procedure":{"type":"heat_transfer"}}` |
| Procedures | Magnetostatic — Linear 2D magnetostatics: nodal A_z, coil current, magnetization, B and Maxwell-stress force | ready | `model.step.create {"procedure":{"type":"magnetostatic"}}` |

## Loads & BCs

| Panel | Capability | Status | Command |
|---|---|---|---|
| Boundary Conditions | Boundary Condition — Fixed, displacement, symmetry, frictionless or cylindrical support on a set or reference point, or a remote displacement | ready | `model.boundary_condition.create`, `model.boundary_condition.edit`, `model.boundary_condition.delete`, `model.boundary_condition.symmetry`, `model.boundary_condition.remote` |
| Loads | Load — Force, moment, pressure, traction, gravity or body force; hydrostatic pressure, bearing and remote loads; initial temperature and residual stress mapped from another analysis | ready | `model.load.create`, `model.load.edit`, `model.load.delete`, `model.initial_field.map`, `model.initial_field.delete` |
| Flow | Fluid Domain — The box of fluid cells, its fluid, and the obstacle bodies voxelised from their face-tagged surfaces | ready | `model.fluid_domain.create`, `model.fluid_domain.edit`, `model.fluid_domain.delete`, `model.fluid_domain.refine`, `model.fluid_region.create`, `model.fluid_region.edit`, `model.fluid_region.delete` |
| Flow | Inlet & Outlet — Velocity inlets, pressure outlets, walls, moving and slip walls, symmetry planes, periodic faces; held temperatures, heat fluxes and adiabatic faces; conducting solids' temperature limits | ready | `model.fluid_domain.boundary`, `model.fluid_domain.thermal_boundary`, `model.fluid_domain.limit`, `model.fluid_domain.absorbing_layer`, `model.fluid_domain.actuator_disk`, `model.fluid_region.boundary`, `model.fluid_region.check` |

## Interactions

| Panel | Capability | Status | Command |
|---|---|---|---|
| Constraints | Reference Point — A reference point for couplings, loads and boundary conditions | ready | `model.reference_point.create`, `model.reference_point.edit`, `model.reference_point.delete` |
| Constraints | Coupling — Kinematic or distributing coupling of a set to a reference point | ready | `model.coupling.create`, `model.coupling.edit`, `model.coupling.delete` |
| Constraints | Tie — Tie non-matching meshes together (dual mortar constraints) | ready | `interaction.tie`, `interaction.tie.edit`, `interaction.tie.delete` |
| Constraints | Bond — Hold two bodies of the design to each other where their faces touch, bonded or sliding (grid solve) | ready | `interaction.bond`, `interaction.bond.edit`, `interaction.bond.delete` |
| Constraints | Find Bonds — Find where faces of the design's bodies touch, and bond them | ready | `interaction.bond.find` |
| Constraints | Cyclic Symmetry — Model one sector of a rotationally periodic part: its low and high cuts paired node by node about the axis | ready | `model.cyclic_symmetry.create`, `model.cyclic_symmetry.delete` |
| Contact | General Contact — Contact between everything that may touch, or self contact of a surface, with friction (explicit dynamics and nonlinear static steps) | ready | `interaction.contact.general`, `interaction.contact.edit`, `interaction.contact.delete` |
| Contact | Contact Pair — Contact between two surfaces: with friction in explicit dynamics, mortar contact with friction in nonlinear static steps | ready | `interaction.contact.pair` |
| Contact | Find Contacts — Find the parts of the mesh that touch, and make contact pairs of them | ready | `interaction.contact.find` |
| Contact | Rigid Wall — A fixed rigid plane a set's nodes cannot pass, with friction, in an explicit dynamics step | ready | `interaction.rigid_wall`, `interaction.rigid_wall.edit`, `interaction.rigid_wall.delete` |
| Connectors | Bolt Load — Bolt pretension | coming soon (M7) |  |
| Connectors | Spring — Spring or dashpot to the ground or between two points, along a direction or their line | ready | `model.spring.create`, `model.spring.edit`, `model.spring.delete` |
| Connectors | Point Mass — Point mass and rotary inertia at nodes or a reference point | ready | `model.mass.create`, `model.mass.edit`, `model.mass.delete` |
| Connectors | Connector — Mechanical joint, rigid link or 6-DOF bushing between points or to the ground | ready | `model.connector.create`, `model.connector.edit`, `model.connector.delete` |
| Coupled | FSI Interface — The fluid–structure interface | coming soon (M13) |  |

## Solve

| Panel | Capability | Status | Command |
|---|---|---|---|
| Run | Solve — Solve every step in order and show the results | ready | `solve.run` |
| Check | Check Model — Name every missing or bad definition before writing or solving | ready | `model.check` |
| Decks | Abaqus Input — Write an Abaqus input file (.inp) | ready | `deck.write {"format":"abaqus"}` |
| Decks | Nastran Deck — Write Nastran bulk data (SOL 101, 103) | ready | `deck.write {"format":"nastran"}` |
| Decks | LS-DYNA Deck — Write an LS-DYNA keyword file | ready | `deck.write {"format":"lsdyna"}` |
| Decks | OpenFOAM Case — Write a fluid step as an OpenFOAM case directory, for running it in OpenFOAM (snappyHexMesh, pimpleFoam or, for a gas, rhoCentralFoam, an Allrun script) | ready | `deck.openfoam` |
| Decks | Read Deck — Read an Abaqus input deck's model data and the current writer's linear history: mesh, sets, materials, sections, static/frequency/buckling steps, boundary conditions and concentrated loads; unread keywords are listed, not kept | ready | `deck.read` |
| Implicit | Static — Linear static (or coupled temperature–displacement) solve of a step with FieldCraft's own solver; nonlinear static, buckling, heat transfer and the static solve of a body with no mesh in the drop-down | ready | `solve.static`, `solve.nonlinear`, `solve.buckle`, `solve.heat`, `solve.static.grid` |
| Implicit | Frequency — Natural frequencies, mode shapes, participation factors and effective masses of a frequency step; the steady-state response of a harmonic step in the drop-down | ready | `solve.frequency`, `solve.harmonic` |
| Implicit | Random PSD — Base-excited random vibration (PSD) 1σ/3σ RMS displacement and von Mises stress | ready | `solve.psd` |
| Implicit | Cavity — Resonant modes of an electromagnetic cavity step on Nédélec edge elements | ready | `solve.cavity` |
| Implicit | Driven — S-parameters of an electromagnetic driven step's waveguide ports, or the far field of its sources in open space, over a frequency sweep | ready | `solve.driven`, `results.sparameters`, `results.port_modes`, `results.far_field` |
| Implicit | Implicit Dynamic — Linear transient response of an implicit dynamic step by Newmark's average acceleration or HHT-α, on one factorization | ready | `solve.implicit_dynamic` |
| Implicit | Magnetostatic — Linear 2D magnetostatics of a magnetostatic step: nodal A_z, B and Maxwell-stress force per unit depth | ready | `solve.magnetostatic` |
| Explicit | Explicit — Transient dynamics of an explicit step by central differences (contact and erosion coming in M10) | ready | `solve.explicit` |
| Explicit | Blast & Impact — EOS-driven fluids with fluid–structure contact (ALE or SPH) | coming soon (M14) |  |
| Fluids | Lattice Boltzmann — Lattice Boltzmann flow of a fluid step on the CPU or a GPU, with wall forces, and the heat it carries | ready | `solve.fluid`, `solve.settings`, `solve.outlet_reflection` |
| Fluids | Fluid–Structure — Coupled fluid and structure solve | coming soon (M13) |  |

## Results

| Panel | Capability | Status | Command |
|---|---|---|---|
| Display | Deformed — The deformed shape of a solved step, to scale | ready | `results.deformed`, `results.clear` |
| Display | Contours — Contours of displacement and stress, with a legend | ready | `results.contour`, `results.view.save` |
| Display | Mode Shapes — Mode shapes and frequencies of a frequency step | ready | `results.modes` |
| Display | Animate — Animate the deformed shape, a mode or an explicit step's frames | ready | `results.animate`, `results.frame` |
| Query | Probe — Displacement, rotation, reaction and stress at nodes, element section forces, a mode shape, or an explicit field frame (or click the model) | ready | `solve.probe`, `solve.history` |
| Query | Reactions — Reaction force and moment sums per set | ready | `results.reactions`, `results.export.csv` |
| Query | Fluid Measurements — Saved-frame face averages, flow, heat rates and pressure drop, with CSV | ready | `results.fluid.measure` |
| Query | Forces — A finite-volume step's wall forces: C_d and C_l over an averaging window, and the Strouhal number | ready | `results.fluid.forces` |
| Query | Linearize — Membrane, bending and peak stresses along a path through a wall (ASME VIII-2 Annex 5-A) | ready | `results.linearize` |
| Query | Fatigue — Stress-life fatigue of a linear static step: life, damage and safety factor under a cycled load or a rainflow-counted history | ready | `results.fatigue`, `model.fatigue.set`, `model.fatigue.delete` |
| Query | Free Body — Free-body forces across a cut | coming soon (M9) |  |
| Plots | XY Plot — Plot a quantity against the load factor, time or mode | ready | `results.xy` |
| Plots | Path Plot — Interpolate a solid nodal field along a reference-coordinate path, with CSV export | ready | `results.path` |
| Plots | Cut — Section cuts through the model | coming soon (M9) |  |
| Plots | Display Group — Show and hide parts of the model | coming soon (M9) |  |
| Plots | Streamlines — A fluid step's velocity, pressure or temperature on slices and obstacles, speed or temperature along streamlines, and signed wall heat per area | ready | `results.streamlines`, `results.slice`, `results.surface` |
| Files | Export VTU — Write a solved step as VTK unstructured grids for ParaView | ready | `results.export.vtu`, `results.export.animation`, `results.render.save`, `results.render.delete` |
| Files | OpenFOAM Results — Read the results of an OpenFOAM case written from a fluid step, as the step's results for viewing | ready | `results.openfoam` |
| Files | Import VTU — Open an external result grid or PVD time series and keep it with the model | ready | `results.import.vtu`, `results.external.view` |
| Files | Convergence — Mesh convergence studies | coming soon (M9) |  |

## Tools

| Panel | Capability | Status | Command |
|---|---|---|---|
| Model | Model Info — Node and element counts and the model summary | ready | `model.info`, `model.rename` |
| File | Open Model — Open a .fc model | ready | `file.open`, `file.new` |
| File | Samples — Open a sample model, ready to solve | ready | `file.sample` |
| File | Save — Save the model to its .fc file | ready | `file.save` |
| File | Save As — Save the model to a new .fc file | ready | `file.save_as` |
| File | Recover — Open a model autosaved by an app that crashed or closed with unsaved changes | ready | `file.recover`, `file.recovery.list`, `file.recovery.discard` |
| View | Show All — Show every item hidden in the viewport (hide, show and isolate items from the browser) | ready | `view.show_all`, `view.save`, `view.restore`, `view.delete`, `view.list`, `view.image.save`, `view.spacemouse.settings`, `view.spacemouse.set`, `view.spacemouse.button.set`, `view.spacemouse.driver.status`, (`view.hide`), (`view.show`), (`view.isolate`) |
| View | Section View — Cut the model by a plane and close the cut: the mesh sliced with its field on the plane, the design's bodies capped in their colours | ready | `view.section`, `view.style` |
| History | Undo — Undo the last command that changed the model | ready | `edit.undo`, (`edit.journal.step`), (`edit.roll`) |
| History | Redo — Redo the command undone last | ready | `edit.redo` |
| Help | Report a Bug — Draft a GitHub bug report with the version, the OS and the last error; you review it, and nothing is sent until you submit it | ready | `diagnostics.bug_report`, `diagnostics.crash_reports`, `diagnostics.crash_report`, `diagnostics.crash_reports.delete`, `app.update.check` |
