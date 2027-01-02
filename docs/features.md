# Features

Generated from the capability catalogue (`crates/engine/src/catalogue.rs`) by
`cargo run -p fieldcraft-cli -- features > docs/features.md`; a test fails when it is out of date.
Every entry is a toolbar button. **Ready** entries run their command; **coming soon** entries are
shown greyed with the roadmap milestone that brings them (ROADMAP.md). Scripts, the command line,
the control channel and AI agents over MCP (docs/mcp.md) run the same commands.

## Geometry

| Panel | Capability | Status | Command |
|---|---|---|---|
| Import | Open Design — Open a SolidCraft design or CAD file (STEP, IGES, FreeCAD, Rhino) with named faces and placed bodies | ready | `geometry.open` |
| Import | Triangle Mesh — Read a triangle surface (3MF, STL, OBJ, PLY, glTF) | ready | `geometry.import.mesh` |
| Inspect | Bodies — List the open design's bodies, volumes and named faces, edges and vertices | ready | `geometry.bodies`, `geometry.centre`, `geometry.features` |
| Inspect | Check Geometry — Short edges, small and sliver faces and near faces against the element size, located | ready | `geometry.check` |
| Inspect | Check Surface — Weld, closed, manifold, orientation and self-intersection checks; feature edges | ready | `mesh.surface.check` |
| Inspect | Tessellate — Tessellate a body into a face-tagged boundary surface | ready | `geometry.tessellate` |
| Reference | Datum Plane — A datum plane: principal plane and offset, three points or datum points, point and normal, normal to an axis | ready | `geometry.datum`, (`geometry.datum.edit`), (`geometry.datum.delete`), (`geometry.datum.suppress`) |
| Reference | Datum Axis — A datum axis: principal axis, two points or datum points, point and direction | ready | `geometry.datum.axis`, (`geometry.datum.axis.edit`) |
| Reference | Datum Point — A datum point: coordinates, a mesh vertex, along an edge, a face's centre, an axis through a plane | ready | `geometry.datum.point`, (`geometry.datum.point.edit`) |
| Reference | Partition — Cut bodies into cells by a datum plane; the two faces of each cut are paired by name | ready | `geometry.partition`, (`geometry.partition.delete`), (`geometry.partition.suppress`) |
| Clean up | Merge Faces — Mesh adjacent faces as one (virtual topology): a fillet in pieces, a face split by an imprint; the B-rep is unchanged | ready | `geometry.faces.merge`, (`geometry.faces.merge.delete`) |
| Clean up | Absorb Faces — Absorb tiny and sliver faces into a neighbour for meshing, one picked or every one Check Geometry found | ready | `geometry.face.absorb` |
| Clean up | Split Face — Split a face along a datum plane for meshing only: two faces on its surface, the cut an edge between them | ready | `geometry.face.split`, (`geometry.face.split.delete`) |
| Clean up | Defeature — Take small holes, fillets, chamfers and bosses out for meshing, from a proposal list with each one on or off | ready | `geometry.defeature`, `geometry.defeature.propose`, (`geometry.defeature.delete`) |
| Clean up | Stitch — Close an imported surface's gaps under a tolerance: open points welded, T-junctions split | ready | `geometry.stitch`, (`geometry.stitch.delete`) |
| Clean up | Midsurface — Turn a thin-walled solid into surfaces halfway through its walls for shell meshes, each with its thickness | ready | `geometry.midsurface`, `geometry.midsurface.propose`, (`geometry.midsurface.delete`) |
| Parts | Instances — Part instances placed from SolidCraft occurrences | ready | `assembly.instance`, (`assembly.instance.rename`) |
| Parts | Set from Instance — A named geometry set holding the bodies of one part instance, or of every instance of a component | ready | `assembly.instance.set` |
| Parts | Position — Move or rotate a part instance | coming soon (M7) |  |
| Parts | Pattern — Linear or circular copies of a part instance | coming soon (M7) |  |
| Regions | Set — A set of nodes, elements and faces, or of named geometry that survives remeshing | ready | `model.set.create`, `model.set.edit`, `model.set.delete`, `model.set.resolve`, `mesh.on_geometry` |
| Regions | Reference Point — A reference point for couplings, loads and boundary conditions | ready | `model.reference_point.create`, `model.reference_point.edit`, `model.reference_point.delete` |
| Regions | Fluid Domain — The box of fluid cells, its fluid, and the obstacle bodies voxelised from their face-tagged surfaces | ready | `model.fluid_domain.create`, `model.fluid_domain.edit`, `model.fluid_domain.delete`, `model.fluid_domain.refine`, `model.fluid_region.create`, `model.fluid_region.edit`, `model.fluid_region.delete` |
| Export | Export Named STEP — Write placed CAD bodies and named geometry sets to a flat STEP file | ready | `geometry.export.step` |

## Mesh

| Panel | Capability | Status | Command |
|---|---|---|---|
| Volume | Hex Mesh — Structured hex mesh of a body: automatic, or extruded, swept, revolved, mapped or decomposed (the Method drop-down) | ready | `mesh.hex.generate`, (`mesh.hex.mapped`), (`mesh.hex.detect`), (`mesh.hex.extrude`), (`mesh.hex.sweep`) |
| Volume | Tet Mesh — Generate Tet4 or Tet10 meshes with automatic or independent boundaries, or require shared Tet4 faces on selected planar CAD interfaces | ready | `mesh.tet.generate` |
| Volume | Partitioned Mesh — One mesh of a partitioned part, a method per cell (hex, tet, or all hex as conforming blocks); cells joined across partitions, tet cells to hex cells through conforming pyramids | ready | `mesh.cells`, (`mesh.hex.blocks`) |
| Volume | Octree Hex — Unstructured all-hex mesh of any part: adaptive grid, boundary layers on every sharp edge, untangled and proven valid | ready | `mesh.hex.octree` |
| Volume | Sweep Hex — Structured hex mesh of a body swept from a source face to a target face: Hex Mesh with the Sweep method | ready | `mesh.hex.generate {"method":"sweep"}` |
| Volume | Revolve Hex — Structured hex mesh of a body revolved about an axis: Hex Mesh with the Revolve method | ready | `mesh.hex.generate {"method":"revolve"}` |
| Volume | Mesh Plan — A hex-meshing plan from the features that built a body (sweeps, blocks, O-grids, layers, imprints, copies); saved, editable, applied with the structured meshers | ready | `mesh.plan`, `mesh.plan.apply`, `mesh.plan.delete` |
| Volume | Mesh Block — A mapped block of hex, wedge or quad elements between corner points; projection blocking (a block topology projected onto the part) | ready | `mesh.block`, `mesh.hex.project` |
| Volume | Loft Hex — Structured hex mesh of a body lofted between unlike cross-sections | coming soon (M5) |  |
| Volume | Decompose — Find sweepable and mappable regions of 3D parts (extruded cross-sections are already cut into blocks by Hex Mesh) | coming soon (M5) |  |
| Volume | Hex-Dominant — Hex-dominant mesh by recombining tets | coming soon (M6) |  |
| Volume | Polycube — Polycube hex mesh of blocky parts | coming soon (M6) |  |
| Volume | Quad Faces — All-quad meshes of faces on shared edge nodes, for the structured hex meshers | coming soon (M5) |  |
| Volume | Delaunay Points — Delaunay tetrahedralization of a point list (debugging aid) | ready | `mesh.delaunay.points` |
| Volume | Quadratic — Second-order elements with mid-side nodes on the geometry | coming soon (M2) |  |
| Surface | Tri Surface Mesh — Triangle (tri3) mesh of surfaces (midsurfaces) or a solid's skin: conforming where bodies share an edge, faces and edges tagged; the section decides what the elements are | ready | `mesh.shell`, (`mesh.planar`) |
| Surface | Quad Surface Mesh — All-quadrilateral (quad4) mesh of surfaces or a solid's skin: the triangle mesh recombined in pairs and split once, conforming where bodies share an edge | ready | `mesh.shell {"kind":"quad4"}` |
| Surface | Quad-Dominant Surface Mesh — Mostly quadrilaterals with a few triangles where the surface needs them: the triangle mesh recombined in pairs at the size, four-sided faces mapped on their side nodes, conforming where bodies share an edge | ready | `mesh.shell {"allow_triangles":true,"kind":"quad4","method":"fast"}` |
| Line | Line Mesh — Beam or truss elements along the curves of a 2D or 3D sketch, the edges of a body (sharing its mesh's nodes) or SolidCraft frame members (with their sections and orientations): nodes on the curves, joined where curves meet, crossings reported, tagged so sets on the curves follow a re-mesh | ready | `mesh.line.generate` |
| Seed | Seed Edges — Element counts or sizes per design edge, or on every edge of a face, with bias and an exact, minimum or free constraint; the meshers honour them | ready | `mesh.seed.edge`, `mesh.seed.clear`, `mesh.seed.list` |
| Seed | Local Size — Element size on faces or bodies, in a box or in a sphere, growing away at a set rate; every mesher honours it | ready | `mesh.size.set`, `mesh.size.clear`, `mesh.size.list` |
| Seed | Global Size — One element size for the whole model; every mesher starts from it | ready | `mesh.size.global`, `mesh.size.global.clear` |
| Seed | Curvature — Refine by curvature and proximity | coming soon (M2) |  |
| Seed | Seed Faces — Seed every edge of design faces to a count or size, with bias | ready | `mesh.seed.face` |
| Seed | Size Growth — The size field's growth rate away from a size control or an edge seed | ready | `mesh.size.growth` |
| Improve | Relax Nodes — Relax the nodes inside a sphere to fix spikes and slivers; surface nodes slide on the geometry; kept as a field to apply again after a remesh | ready | `mesh.node.relax`, `mesh.node.relax.apply`, `mesh.node.relax.delete` |
| Improve | Move Nodes — Drag nodes of the mesh, the nodes round them following by a falloff or harmonically, on the geometry; the original drawn as a ghost and the elements coloured by how their quality changes | ready | `mesh.node.move` |
| Improve | Smooth — Smooth node positions, keeping every element valid | coming soon (M6) |  |
| Improve | Untangle — Repair inverted elements | coming soon (M6) |  |
| Improve | Layers — Boundary padding and layers through thin walls | coming soon (M6) |  |
| Edit | Node — Add a node | ready | `mesh.node.add`, `mesh.node.remove` |
| Edit | Straight Member — Mesh a straight member between two nodes | ready | `mesh.member.create`, `mesh.member.array`, `mesh.member.subdivide`, `mesh.member.extrude` |
| Edit | Element — Add an element on existing nodes | ready | `mesh.element.add`, `mesh.element.remove`, `mesh.clear` |
| Edit | Mirror Mesh — Mirror a body's mesh across a plane, joined on the plane (mesh half a symmetric part) | ready | `mesh.mirror` |
| Edit | Merge Nodes — Merge coincident nodes, keeping sets, loads and boundary conditions on the survivors; check for duplicates and cracks, renumber | ready | `mesh.node.merge`, `mesh.renumber` |
| Edit | Remesh Region — Remesh a region in place; split and collapse elements | coming soon (M6) |  |
| Edit | Tag Geometry — Tag elements, faces, edges and nodes with the geometry they mesh | ready | `mesh.tag`, `mesh.tag.clear` |
| Edit | Orphan Mesh — Import a mesh without geometry (Gmsh MSH 4.1) | ready | `mesh.import.orphan` |
| Check | Quality — Quality metrics and the certified validity check, failing elements listed | ready | `mesh.quality` |
| Check | Mark Bad Elements — Mark the elements below quality limits as a set, located and drawn in the marker colour | ready | `mesh.quality.mark` |
| Check | Verify Set — Quality metrics and the certified validity check of one set's elements, the worst listed | ready | `mesh.verify` |
| Check | Check Duplicates — Check the mesh for coincident nodes and cracks, changing nothing | ready | `mesh.check.duplicates` |

## Materials

| Panel | Capability | Status | Command |
|---|---|---|---|
| Materials | Material — Elastic (isotropic, orthotropic) material with density; hyperelasticity for nonlinear steps; temperature tables; Tait PVT behaviour; a fluid's viscosity, and latent heat where it melts and freezes | ready | `model.material.create`, `model.material.edit`, `model.material.delete`, `model.material.pvt`, `model.material.specific_volume`, `model.material.phase_change` |
| Materials | Material strength — Explicit yield and ultimate tensile strengths | ready | `model.material.strength` |
| Materials | Plasticity — Von Mises plasticity: bilinear, hardening table or Johnson–Cook | ready | `model.material.plasticity` |
| Materials | Fatigue Data — Stress-life (S-N) data: a Basquin or tabulated curve and endurance limit, for fatigue post-processing | ready | `model.material.fatigue` |
| Materials | Hyperelastic — A rubber-like material for nonlinear steps: neo-Hookean, Mooney–Rivlin or Yeoh on the isotropic constants | ready | `model.material.create {"hyperelastic":{"type":"neo_hookean"}}` |
| Materials | Damage — Johnson–Cook damage and element erosion | ready | `model.material.damage` |
| Materials | Thermal — A material with conductivity, specific heat and expansion, for heat transfer and thermal stress | ready | `model.material.create {"thermal":{}}` |
| Materials | Equation of State — Polynomial, ideal gas, Mie–Grüneisen, JWL and tabulated equations of state | coming soon (M11) |  |
| Materials | Electromagnetic — A material's relative permittivity, permeability and in-plane magnetization, for cavity and magnetostatic steps | ready | `model.material.create {"elastic":null,"electromagnetic":{}}` |
| Materials | Add Library Material — Add a material from the built-in library of standard steels and alloys | ready | `model.material.library.add`, `model.material.library.list` |
| Materials | Calibrate — Fit material constants to test data | coming soon (M17) |  |
| Sections | Section — Solid, shell (shell thickness), beam, rod, 2D (plane stress, plane strain, axisymmetric) or axisymmetric shell section assigned to a set, with its element formulation | ready | `model.section.create`, `model.section.edit`, `model.section.delete`, `model.beam.orientation`, `model.beam.orientation.clear` |
| Sections | Composite — Composite layups and continuum shells | coming soon (M8) |  |
| Sections | Section Properties — A beam section's area, second moments, principal axes, torsion constant, shear centre, warping constant and shear flexibility, computed from its outline | ready | `model.section.compute` |
| Sections | Outline Section — A beam section of any shape, angles, channels and tees included, from the points of its outline, a closed sketch or a DXF drawing | ready | `model.section.outline.create`, `model.section.outline.edit`, `model.section.outline.preview` |
| Sections | Orientation — Material orientations | coming soon (M8) |  |

## Interactions

| Panel | Capability | Status | Command |
|---|---|---|---|
| Constraints | Bond — Hold two bodies of the design to each other where their faces touch, bonded or sliding (grid solve) | ready | `interaction.bond`, `interaction.bond.edit`, `interaction.bond.delete` |
| Constraints | Find Bonds — Find where faces of the design's bodies touch, and bond them | ready | `interaction.bond.find` |
| Constraints | Cyclic Symmetry — Model one sector of a rotationally periodic part: its low and high cuts paired node by node about the axis | ready | `model.cyclic_symmetry.create`, `model.cyclic_symmetry.delete` |
| Constraints | Tie — Tie non-matching meshes together (dual mortar constraints) | ready | `interaction.tie`, `interaction.tie.edit`, `interaction.tie.delete` |
| Constraints | Coupling — Kinematic or distributing coupling of a set to a reference point | ready | `model.coupling.create`, `model.coupling.edit`, `model.coupling.delete` |
| Constraints | Rigid Wall — A fixed rigid plane a set's nodes cannot pass, with friction, in an explicit dynamics step | ready | `interaction.rigid_wall`, `interaction.rigid_wall.edit`, `interaction.rigid_wall.delete` |
| Contact | General Contact — Contact between everything that may touch, or self contact of a surface, with friction (explicit dynamics and nonlinear static steps) | ready | `interaction.contact.general`, `interaction.contact.edit`, `interaction.contact.delete` |
| Contact | Contact Pair — Contact between two surfaces: with friction in explicit dynamics, mortar contact with friction in nonlinear static steps | ready | `interaction.contact.pair` |
| Contact | Find Contacts — Find the parts of the mesh that touch, and make contact pairs of them | ready | `interaction.contact.find` |
| Connectors | Spring — Spring or dashpot to the ground or between two points, along a direction or their line | ready | `model.spring.create`, `model.spring.edit`, `model.spring.delete` |
| Connectors | Point Mass — Point mass and rotary inertia at nodes or a reference point | ready | `model.mass.create`, `model.mass.edit`, `model.mass.delete` |
| Connectors | Connector — Mechanical joint, rigid link or 6-DOF bushing between points or to the ground | ready | `model.connector.create`, `model.connector.edit`, `model.connector.delete` |
| Connectors | Bolt Load — Bolt pretension | coming soon (M7) |  |
| Connectors | Bolt Pretension — Pretension a bolt | coming soon (M7) |  |
| Connectors | Weld — Weld connections | coming soon (M7) |  |
| Coupled | FSI Interface — The fluid–structure interface | coming soon (M13) |  |

## Loads & BCs

| Panel | Capability | Status | Command |
|---|---|---|---|
| Supports | Boundary Condition — Fixed, displacement, symmetry, frictionless or cylindrical support on a set or reference point, or a remote displacement | ready | `model.boundary_condition.create`, `model.boundary_condition.edit`, `model.boundary_condition.delete` |
| Supports | Symmetry Plane — A symmetry condition on the faces of a datum plane | ready | `model.boundary_condition.symmetry` |
| Supports | Remote Displacement — A point's translations and rotations imposed on a region | ready | `model.boundary_condition.remote` |
| Loads | Load — Force, moment, pressure, traction, gravity or body force; hydrostatic pressure, bearing and remote loads; initial temperature and residual stress mapped from another analysis; the pressure and shear of a solved flow | ready | `model.load.create`, `model.load.edit`, `model.load.delete`, `model.load.from_fluid`, `model.initial_field.map`, `model.initial_field.delete` |
| Time histories | Amplitude — A named time history (tabular, smooth step or periodic) that scales loads and prescribed displacements or temperatures in explicit and transient heat steps | ready | `model.amplitude.create {"type":"tabular"}`, `model.amplitude.edit`, `model.amplitude.delete`, `model.amplitude.import_csv` |
| Flow | Inlet & Outlet — Velocity inlets, pressure outlets, walls, moving and slip walls, symmetry planes, periodic faces; held temperatures, heat fluxes and adiabatic faces; conducting solids' temperature limits | ready | `model.fluid_domain.boundary`, `model.fluid_domain.thermal_boundary`, `model.fluid_domain.limit`, `model.fluid_domain.absorbing_layer`, `model.fluid_domain.actuator_disk`, `model.fluid_region.boundary`, `model.fluid_region.check` |

## Steps

| Panel | Capability | Status | Command |
|---|---|---|---|
| Steps | Step — A static, buckling, frequency, dynamic, heat, magnetostatic or fluid step with its output | ready | `model.step.create`, `model.step.edit`, `model.step.delete` |
| Steps | Activate — Choose which loads and boundary conditions act in a step | ready | `model.step.activate` |
| Steps | Step Table — The step by load and boundary condition table | ready | `model.activity` |
| Steps | Nonlinear — A nonlinear static step: large deformation, increments and load paths | ready | `model.step.create {"procedure":{"type":"nonlinear_static"}}` |
| Steps | Explicit — An explicit dynamic step: impact and fast transients by central differences | ready | `model.step.create {"procedure":{"type":"explicit_dynamic"}}` |
| Steps | Heat Transfer — A steady or transient heat transfer step | ready | `model.step.create {"procedure":{"type":"heat_transfer"}}` |
| Steps | Implicit Dynamic — A linear implicit dynamic step: the transient response to step loads by Newmark's average acceleration or HHT-α, with Rayleigh and dashpot damping | ready | `model.step.create {"procedure":{"type":"implicit_dynamic"}}` |
| Steps | Harmonic — A steady-state harmonic step: the response to loads varying as F cos(ωt + φ) over a frequency sweep, with Rayleigh, structural and dashpot damping | ready | `model.step.create {"procedure":{"type":"harmonic"}}` |
| Steps | Cavity — The resonant modes of an electromagnetic cavity inside its conductors, with each mode's quality factor when a conductor has finite conductivity | ready | `model.step.create {"procedure":{"type":"cavity"}}` |
| Steps | Magnetostatic — Linear 2D magnetostatics: nodal A_z, coil current, magnetization, B and Maxwell-stress force | ready | `model.step.create {"procedure":{"type":"magnetostatic"}}` |
| Studies | Parameter Study — Run a model over a range of parameters | coming soon (M22) |  |
| Studies | Optimise — Optimise parameters against a goal | coming soon (M22) |  |
| Run | Solve — Solve every step in order and show the results; the drop-down lists every solver, each opening its form | ready | `solve.run`, `solve.static`, `solve.nonlinear`, `solve.buckle`, `solve.heat`, `solve.static.grid`, `solve.frequency`, `solve.harmonic`, `solve.explicit`, `solve.fluid`, `solve.settings`, `solve.outlet_reflection`, `solve.psd`, `solve.cavity`, `solve.driven`, `results.sparameters`, `results.port_modes`, `results.far_field`, `solve.implicit_dynamic`, `solve.magnetostatic` |
| Run | Check Model — Name every missing or bad definition before writing or solving | ready | `model.check`, `model.mass` |
| Run | Blast & Impact — EOS-driven fluids with fluid–structure contact (ALE or SPH) | coming soon (M14) |  |
| Run | Fluid–Structure — Coupled fluid and structure solve | coming soon (M13) |  |

## View

| Panel | Capability | Status | Command |
|---|---|---|---|
| Shape | Deformed — The deformed shape of a solved step, to scale | ready | `results.deformed`, `results.clear` |
| Shape | Mode Shapes — Mode shapes and frequencies of a frequency step | ready | `results.modes` |
| Shape | Animate — Animate the deformed shape, a mode or an explicit step's frames | ready | `results.animate`, `results.frame` |
| Fringes | Contours — Contours of displacement and stress, with a legend | ready | `results.contour`, `results.view.save` |
| Fringes | Beam Diagrams — Force and moment diagrams on the beams, and members coloured by them | ready | `results.beam.show` |
| Fringes | Cut — Section cuts through the model | coming soon (M9) |  |
| Fringes | Flow Slice — A fluid step's velocity, pressure, temperature or vorticity on a slice | ready | `results.slice` |
| Fringes | Flow on Surfaces — Colour a fluid step's obstacles by a field | ready | `results.surface` |
| Fringes | Vectors — Vector fields as arrows | coming soon (M9) |  |
| Fringes | Iso-surface — Surfaces of constant value | coming soon (M9) |  |
| Fringes | Envelope — The largest and smallest values over steps and frames | coming soon (M9) |  |
| Flow | Streamlines — A fluid step's velocity, pressure or temperature on slices and obstacles, speed or temperature along streamlines, and signed wall heat per area | ready | `results.streamlines` |
| Flow | Particle Traces — Particles carried by a flow | coming soon (M12) |  |

## Graphs

| Panel | Capability | Status | Command |
|---|---|---|---|
| Plots | XY Plot — Plot a quantity against the load factor, time or mode | ready | `results.xy` |
| Plots | Path Plot — Interpolate a solid nodal field along a reference-coordinate path, with CSV export | ready | `results.path` |
| Plots | Result Histories — Time histories of a solved explicit step: energies, momentum, constraint and contact forces | ready | `solve.history` |
| Frequency | Frequency Response — Response against frequency | coming soon (M16) |  |
| Frequency | Spectrum — The frequency content of a response | coming soon (M16) |  |
| Frequency | PSD Response — Random vibration response over frequency | coming soon (M16) |  |
| Frequency | S-Parameters — Scattering parameters over frequency | coming soon (M19) |  |
| Studies | Convergence — Mesh convergence studies | coming soon (M9) |  |
| Studies | Mode Participation — How much each mode contributes to a response | coming soon (M16) |  |

## Evaluate

| Panel | Capability | Status | Command |
|---|---|---|---|
| Values | Probe — Displacement, rotation, reaction and stress at nodes, element section forces, a mode shape, or an explicit field frame (or click the model) | ready | `solve.probe` |
| Values | Reactions — Reaction force and moment sums per set | ready | `results.reactions` |
| Values | Beam Forces — Axial, shear, torque and bending moments along beam members, with CSV export | ready | `results.beam.diagram` |
| Values | Inspect Beam — The stress over a beam's cross-section, at a cut that slides along the member | ready | `results.beam.section` |
| Values | Beam Stress — Von Mises and normal stress in beam sections from all six section forces, with a yield safety factor | ready | `results.beam.stress` |
| Values | Free Body — Free-body forces across a cut | coming soon (M9) |  |
| Values | Difference — A nodal field of one result less that of another, node by node: load cases or frames | ready | `results.difference` |
| Values | Max / Min — The largest and smallest values of a field, located | coming soon (M9) |  |
| Assess | Linearize — Membrane, bending and peak stresses along a path through a wall (ASME VIII-2 Annex 5-A) | ready | `results.linearize` |
| Assess | Safety Factor — Safety factor against an allowable | coming soon (M9) |  |
| Assess | Fatigue — Stress-life fatigue of a linear static step: life, damage and safety factor under a cycled load or a rainflow-counted history | ready | `results.fatigue`, `model.fatigue.set`, `model.fatigue.delete` |
| Assess | Failure Criteria — Failure indices of composite layups | coming soon (M18) |  |
| Assess | Buckling Factors — Buckling load factors of a buckling step | coming soon (M9) |  |
| Flow | Fluid Measurements — Saved-frame face averages, flow, heat rates and pressure drop, with CSV | ready | `results.fluid.measure` |
| Flow | Heat Balance — Heat in, out, into the walls and stored over a time window, with what is left over | ready | `results.fluid.energy` |
| Flow | Heat Exchanger — A hot and a cold stream's duty, effectiveness, log-mean temperature difference and transfer units | ready | `results.fluid.exchanger` |
| Flow | Forces — A finite-volume step's wall forces: C_d and C_l over an averaging window, and the Strouhal number | ready | `results.fluid.forces` |
| Flow | Energy Balance — Energy balance of a transient step | coming soon (M9) |  |

## Export

| Panel | Capability | Status | Command |
|---|---|---|---|
| Files | Export VTU — Write a solved step as VTK unstructured grids for ParaView | ready | `results.export.vtu` |
| Files | Export Results (CSV) — Write probe or reaction results as a CSV file | ready | `results.export.csv` |
| Files | OpenFOAM Results — Read the results of an OpenFOAM case written from a fluid step, as the step's results for viewing | ready | `results.openfoam` |
| Files | Import VTU — Open an external result grid or PVD time series and keep it with the model | ready | `results.import.vtu`, `results.external.view` |
| Media | Save Image — Write the view as a PNG image | ready | `view.image.save` |
| Media | Export Animation — Draw a saved render picture by picture into a video | ready | `results.export.animation`, `results.render.save`, `results.render.delete` |
| Report | Report — A report of the model and its results | coming soon (M9) |  |
| Report | Compare Runs — Compare the results of two runs | coming soon (M9) |  |
| Report | Results Library — Keep and reuse results | coming soon (M9) |  |

## Tools

| Panel | Capability | Status | Command |
|---|---|---|---|
| Model | Model Info — Node and element counts and the model summary | ready | `model.info`, `model.rename` |
| File | Open Model — Open a .fc model | ready | `file.open`, `file.new` |
| File | Samples — Open a sample model, ready to solve | ready | `file.sample` |
| File | Save — Save the model to its .fc file | ready | `file.save` |
| File | Save As — Save the model to a new .fc file | ready | `file.save_as` |
| File | Recover — Open a model autosaved by an app that crashed or closed with unsaved changes | ready | `file.recover`, `file.recovery.list`, `file.recovery.discard` |
| File | Abaqus Input — Write an Abaqus input file (.inp) | ready | `deck.write {"format":"abaqus"}` |
| File | Nastran Deck — Write Nastran bulk data (SOL 101, 103) | ready | `deck.write {"format":"nastran"}` |
| File | LS-DYNA Deck — Write an LS-DYNA keyword file | ready | `deck.write {"format":"lsdyna"}` |
| File | OpenFOAM Case — Write a fluid step as an OpenFOAM case directory, for running it in OpenFOAM (snappyHexMesh, pimpleFoam or, for a gas, rhoCentralFoam, an Allrun script) | ready | `deck.openfoam` |
| File | Read Deck — Read an Abaqus input deck's model data and the current writer's linear history: mesh, sets, materials, sections, static/frequency/buckling steps, boundary conditions and concentrated loads; unread keywords are listed, not kept | ready | `deck.read` |
| File | Export STL — Write the mesh's outer surface (or a set's faces) as binary STL | ready | `mesh.export.stl` |
| File | Export Netgen Mesh — Write a linear 2D or 3D mesh with named regions and boundaries as Netgen VOL | ready | `mesh.export.vol` |
| File | Units — The units the model is shown and typed in | ready | `model.units` |
| View | Show All — Show every item hidden in the viewport (hide, show and isolate items, or draw a body's mesh as wireframe, from the browser) | ready | `view.show_all`, `view.save`, `view.restore`, `view.delete`, `view.list`, `view.spacemouse.settings`, `view.spacemouse.set`, `view.spacemouse.button.set`, `view.spacemouse.driver.status`, (`view.hide`), (`view.show`), (`view.isolate`), (`view.wireframe`) |
| View | Section View — Cut the model by a plane and close the cut: the mesh sliced with its field on the plane, the design's bodies capped in their colours | ready | `view.section`, `view.style` |
| View | Display Group — Show and hide parts of the model | coming soon (M9) |  |
| History | Undo — Undo the last command that changed the model | ready | `edit.undo`, (`edit.journal.step`), (`edit.roll`) |
| History | Redo — Redo the command undone last | ready | `edit.redo` |
| Help | Report a Bug — Draft a GitHub bug report with the version, the OS and the last error; you review it, and nothing is sent until you submit it | ready | `diagnostics.bug_report`, `diagnostics.crash_reports`, `diagnostics.crash_report`, `diagnostics.crash_reports.delete`, `app.update.check`, `app.version` |
