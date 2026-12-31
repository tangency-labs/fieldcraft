# Architecture

FieldCraft turns geometry into finite element models, writes them for the solvers engineers
already use, and solves linear problems itself.

```
SolidCraft B-rep ──tessellate──▶ boundary surface ──▶ volume mesh ──▶ FE model ──▶ Abaqus .inp
 (solidcraft-kernel)           (welded, watertight,   tet (Delaunay)   materials,     Nastran .bdf
                                face-tagged)          hex (core goal)  sections,      LS-DYNA .k
                                                                       BCs, loads,  ──▶ own linear
                                                                       steps            solver
```

## Crates and layers

`cargo xtask layers` enforces the table in `xtask/src/layers.rs`: a crate may depend only on
crates in strictly lower layers.

| Layer | Crate | Role | Status |
|---|---|---|---|
| L0 | `fieldcraft-model` | Solver-neutral FE model: nodes and elements by label, their geometry tags, sets, materials, sections, couplings, BCs, loads and steps, the model check and the resolved view the writers read. Knows no file format and no geometry type. | started |
| L0 | `fieldcraft-parallel` | Deterministic data parallelism for the solvers: fixed work partitions on a rayon pool, results in block order, the thread-count setting (`FIELDCRAFT_THREADS`, `threads`); sequential in the browser. No workspace dependencies. | started |
| L0 | `fieldcraft-build-info` | What a binary was built from (commit, target, profile, compiler), recorded by its build script; the apps alone use it and hand it to the engine when they start | done |
| L0 | `fieldcraft-spacemouse` | 3D mouse motion processing, pure and without I/O: the 1€ filter, the radial dead zone, the response curve, locks and dominant axis, the axis mappings, the settings and their tolerant loading. | started |
| L1 | `fieldcraft-geometry` | The only door to SolidCraft: opens `.solidcraft` designs (rebuilt from their timeline, bodies with persistent face names), B-rep bodies, measures, tessellation into a face-tagged `SurfaceMesh`; what FieldCraft opens follows SolidCraft's format table (`formats`); triangle files (STL, OBJ, PLY, glTF through SolidCraft's mesh readers, `triangles`) and face-tagged 3MF files read into the same type, as surfaces that are never volume-meshed (docs/formats/tagged-mesh.md). No SolidCraft type in its API. | started |
| L1 | `fieldcraft-mesh` | Surface preparation (weld, watertightness, feature edges), robust predicates, Delaunay tetrahedralization and refinement, Voronoi-based optimization, hex meshing, quality metrics. | started |
| L1 | `fieldcraft-fem` | Element kernels shared by every structural solver: the element table (tet4, tet10, wedge6, hex8 full and incompatible modes, hex20 full and reduced), shape functions, quadrature, element stiffness, consistent and lumped mass, body and pressure loads, stresses and their extrapolation, isotropic and orthotropic elasticity, the uniform-strain (one-point) hex8, 2D quad4/tri3 and nodal-pressure tet4 kinematics, `ExplicitShell` (one-point Belytschko–Lin–Tsay quad4 and MITC3 tri3 explicit shells), hourglass shape vectors and element frequency bounds of the explicit solver, objective stress rates and J2/Johnson–Cook return mapping. Pure functions, no solver loop. | started |
| L1 | `fieldcraft-decks` | Abaqus input, Nastran bulk data and LS-DYNA keyword readers and writers, to and from `model`. Text out, no file system; `deck.write` saves it. | started |
| L1 | `fieldcraft-render` | Display data without a GPU dependency: the visible faces, element edges and nodes of a model, the orbit camera, a CPU rasterizer for headless snapshots, geometry surfaces with their face boundaries, deformed shapes and banded contour plots of nodal results, slices, surface values and streamlines of flow fields on grids of cells, picking. | started |
| L2 | `fieldcraft-solver` | Implicit solver: assembly from the resolved model, boundary conditions, sparse direct solution, linear static and modal analysis, stresses and reactions. | started |
| L2 | `fieldcraft-fcm` | Finite cell solver: a linear static step of one body on a Cartesian background grid, with no body-fitted mesh, or of several bodies, each on its own grid and bonded or sliding where faces of theirs touch. Integrated Legendre shape functions of degree 1 to 8 on the cells that hold material, cut cells integrated from the surface's triangles (exactly for the triangulated body, to rounding, where that decides the cell; by quadrature otherwise), supports imposed weakly by Nitsche's method, cut-or-not and inside-or-outside decided by exact predicates. Cells divided where the surface is curved and where the solution is least resolved, in one conforming basis over all levels; material a cell holds in separate pieces has unknowns of its own in each. Uses `mesh` for the boundary surface and the predicates and `solver` for the sparse matrix, the ordering and the Cholesky factorization; a system whose factor would not fit is solved by conjugate gradients with a two-level additive Schwarz preconditioner. `solve.static.grid` solves a static step of bodies of the open design with it, held to each other by the model's bonds. | started |
| L2 | `fieldcraft-fv` | Finite-volume flow solver, the wall zone of the zonal hybrid with the lattice: isothermal weakly compressible Navier–Stokes with p = c_s²ρ, cell-centred and collocated on hex8 and wedge6 meshes through a face list, least-squares gradients (a vertex stencil at walled corners), kinetic-energy-conserving convection, a second-order fractional step (Adams–Bashforth 2 predictor, trapezoidal convective corrector, Crank–Nicolson pressure–density coupling) whose pressure Helmholtz equation is solved by line-preconditioned Chebyshev iteration with a count fixed at set-up; walls in rigid motion, pressure outflow, periodic pairs, inflow and a two-layer receiver port. `solver` gives the Cholesky pivot tolerance and, in tests, the reference factorization. `solve.fluid` reaches it through a fluid region and a `fluid_fv` step (engine `fv`); its results, histories and the Strouhal estimate are the engine's results display. | started |
| L2 | `fieldcraft-explicit` | Explicit dynamics: central-difference time integration with lumped mass, one-point hex8, 2D quad4 (`plane_stress`, `plane_strain`, `axisymmetric`), and 3D `quad4` Belytschko–Lin–Tsay shells with hourglass control, 2D `tri3` and 3D `tri3` MITC3 shells, nodal-pressure tet4, trusses, 2-node structural beams (Timoshenko & Euler–Bernoulli, 6 DOFs/node with finite-rotation `SO(3)` corotational triads), bulk viscosity, rigid walls, applied moments, rotational discrete elements, large deformation with objective rates, plasticity, damage and erosion, energy account, histories and field frames. | started |
| L2 | `fieldcraft-lbm` | Lattice Boltzmann flow solver on the CPU: D3Q19 two-relaxation-time or recursive regularized scheme, bounce-back and slip walls, Zou–He inlets and outlets, convective outlets, obstacles voxelised from the face-tagged surface with exact predicates, momentum-exchange forces per face; a D3Q7 temperature lattice carried by the flow (held temperatures, heat fluxes, adiabatic faces, Boussinesq buoyancy, the heat into every face) and conjugate heat transfer: conduction through the obstacles that conduct, coupled to it at their faces. Uses `mesh` for the predicates and the boundary surface. | started |
| L3 | `fieldcraft-fcm-step` | The grid step without a session: bodies given as their tagged surfaces, held to each other by the model's bonds or, with none between them, bonded where their faces are found to touch, and the model's one static step, solved by `fieldcraft-fcm` and sampled on the surfaces. What `solve.static.grid` and SolidCraft's stress check both run. | started |
| L3 | `fieldcraft-fsi` | Fluid–structure coupling between the L2 solvers (later). | planned |
| L4 | `fieldcraft-doc` | The document: geometry, mesh, model, results, history. | planned |
| L5 | `fieldcraft-io` | `.fc` model files (docs/formats/fieldcraft.md): text model definition, binary mesh, geometry references with content hashes, the journal; atomic saves; autosave storage for crash recovery; read and write roots that confine an automation client's file access (`roots`). Bytes in, bytes out; the file system only in `fs`, `recovery` and `roots` (in the browser, files kept in memory: `memory`). Result files later. | started |
| L6 | `fieldcraft-engine` | Commands (`CommandSpec`), `Session::execute` with rollback and the panic guard, scripts; every file a command names checked against the session's roots (`Session::file_access`); headless pictures of the session (`view`: model, geometry, deformed shape and contours on the CPU rasterizer). | started |
| L7 | `fieldcraft-gpu` | The viewport's GPU pipelines (lit faces, wide lines, MSAA, depth) without a window toolkit, the adapter policy (`FIELDCRAFT_GPU`: hardware GPU, software GPU, CPU rasterizer) and offscreen pictures (`fieldcraft-cli snapshot`). The window draws through the same pipelines. The compute-device registry (`compute`): one device per adapter and feature set, shared by every solver that asks, opened with the most storage buffers per compute stage any solver has asked for (at least WebGPU's default; a larger request reopens it), each device keeping its compiled kernels. `fieldcraft-lbm-gpu`, `fieldcraft-mesh-gpu` and `fieldcraft-fv-gpu` open their devices through it. | started |
| L7 | `fieldcraft-lbm-gpu` | The lattice Boltzmann solver's GPU backend: the CPU scheme's step (TRT or regularized collision with Guo forcing, the per-link wall rules, Zou–He boundaries and convective outlets, momentum exchange, and the temperature lattice with its wall conditions, buoyancy and heat exchange, and the conducting solids with their implicit interface links) as wgpu compute shaders, driven through `lbm`'s `Backend` trait from the flow the CPU prepared; single precision, one population buffer streamed in place (the AA pattern, `docs/manual/fluid/gpu.md`), deterministic per device, checked against the CPU within its tests' tolerances; opt-in per solve (`solve.fluid` with `backend: "gpu"`). Opens its device with `gpu`'s adapter policy. | started |
| L7 | `fieldcraft-mesh-gpu` | Projection smoothing's GPU device: the coloured Winslow sweeps' interior nodes (Winslow's update or the neighbour mean, the guarded step on the scaled Jacobian and edge ratio around the node) as a wgpu compute shader, driven colour by colour through `mesh`'s sweep device while the host moves the boundary nodes on the geometry; single precision about the mesh's centre, deterministic per device, the same verdicts as the CPU's coloured sweeps with a smallest scaled Jacobian within 0.02 of theirs; opt-in per projection (`mesh.hex.project` with `backend: "gpu"`). The shell fields' GPU device (#1463): the colour phases of the orientation and position fields of `mesh.shell`'s field method as wgpu compute shaders, one dispatch per phase and one readback of the summed moves per sweep, driven level by level through `mesh`'s field device (`shell::field::device`), which keeps the hierarchy, the starts, the carry between levels, the caps and the levels too small for a dispatch on the CPU; single precision with every lattice point and link relative to its vertex, deterministic per device, within its stated tolerance of the CPU field; opt-in (`mesh.shell` with `backend: "gpu"`), the mesh made and certified on the CPU. Both open their device with `gpu`'s adapter policy. | started |
| L7 | `fieldcraft-fv-gpu` | The finite-volume zone's GPU backend: the fv step as wgpu compute shaders in single precision. Each cell stores its momentum and its density deviation ρ − ρ_ref; cells are stored by lines, in chunks of 64 lines interleaved by row, and the lines and single cells follow a 3-D Hilbert order. Nine stencil dispatches and 2k pressure sweeps per step; periodic pairs, walls, pressure outflows and inflows (a receiver port is refused, not supported yet). Host tables are f64, rounded to f32 on upload. Its lines are the walks trimmed to the links the bound needs (`Lines::trimmed`). Deterministic per device and checked against the CPU f64 reference. Opens its device through `gpu`'s compute registry. The apps register it as the finite-volume stepper, so `solve.fluid` runs on it when a GPU takes the case. | started |
| L7 | `fieldcraft-spacemouse-hid` | The 3D mouse's device layer (desktop only): finds HID multi-axis controllers, opens them read-only on a background thread with hot-plug, and decodes their reports through the device's report descriptor (SolidCraft's shared crate, reached through the UI kit, which is why it sits at L7) or, where the operating system gives no descriptor, 3Dconnexion's fixed report format (ADR 0002). | started |
| L7 | `fieldcraft-ui-egui`, `fieldcraft-mcp` | Desktop UI in the Craft family's layout, drawn with SolidCraft's UI kit (title bar with quick actions, workspace ribbon from the catalogue, browser, viewport with navigation bar and orientation gizmo, context panel, command search, status messages as view toasts and an optional status bar, the History card; native file pickers as host services, background opening and solving; results display with legend and probe; offscreen capture of the whole window) and control channel requests (docs/control-protocol.md); MCP server over stdio (docs/mcp.md): tools over engine commands, a headless session or the running app through its control channel, read and write roots. | ui, mcp started |
| testkit | `fieldcraft-testkit` | Test tooling, a dev-dependency only: the meshing test corpus (`tests/corpus/*/recipe.json`, analytic shapes) and its runner (`cargo xtask corpus`). | started |
| apps | `fieldcraft`, `fieldcraft-cli`, `fieldcraft-web` | Desktop, command line, browser (docs/web.md). | started |

Rules beyond the layer order:
- Nothing below L7 uses egui, eframe, winit, wgpu or rfd.
- Only `fieldcraft-geometry` uses `solidcraft-*` and `solidcore*`, pinned by tag in the workspace `Cargo.toml`
  ("SolidCraft pin" below). One exception (owner decision, 2026-11-10): `fieldcraft-ui-egui` uses
  SolidCraft's UI kit and look, `solidcraft-ui-kit`, `solidcraft-theme` and `solidcraft-look`, with
  the kit's widget registry `solidcraft-ui-registry`, message catalogues `solidcraft-ui-text`, and
  panel layout core `solidcraft-panel-layout`, and nothing else of SolidCraft's.
- Everything below the apps builds for `wasm32-unknown-unknown`.
- `fieldcraft-geometry`'s non-default `scripts` feature builds designs from SolidCraft command
  scripts (`script_design`, through `solidcraft-engine`) for the test corpus; the library opens
  designs without it.

Opening a STEP or IGES source uses SolidCraft’s in-memory import feature in
`fieldcraft-geometry`. SolidCraft places each product occurrence and supplies body and
face identities. The original CAD file is the geometry source referenced (or embedded)
by the model. Reopening a revised file goes through the usual geometry reconciliation.
A native open runs on the same background job as opening a SolidCraft design.

### SolidCraft pin

`solidcraft-*` come from https://github.com/tangency-labs/solidcraft (formerly
bherbruck/solidcraft, which redirects there), pinned in the workspace `Cargo.toml` by
`tag = "v0.72.0"` (SolidCraft's release, which contains the relicence 615a4adc1f) on every SolidCraft git line: the `solidcraft-*` and `solidcore-*` crates
and the patches. They must all name the same commit, so they resolve to one; `Cargo.lock` records
it. A bare commit needs an explicit owner exception, recorded beside the
pin. The pin lines and the comments there name the tag, so a repin changes them together
(docs/releasing.md, "Repinning SolidCraft"). From v0.40 SolidCraft's
modelling kernel is solidcore (Apache-2.0, a Rust port of NVIDIA's SMLib), which replaced the
truck crates; SolidCraft vendors it in its repository (`solidcore/`). SolidCraft's API takes and
gives solidcore's records (`Vec3`, `Plane`, `Region2`, …), so `fieldcraft-geometry` also depends
on `solidcore-record` and `solidcore-tess`, from SolidCraft's repository at the same commit: bump
them together, or the build carries two copies of them whose types do not match. The desktop UI draws with SolidCraft's UI
kit (`solidcraft-ui-kit`, and the `solidcraft-theme` tokens it draws from) at the same commit, so
FieldCraft is on SolidCraft's egui line (0.38) and moves with it. SolidCraft's `[patch.crates-io]`
does not reach dependents; the workspace repeats the patches its desktop app needs (egui and `egui-wgpu`, stock
apart from SolidCraft's fixes, among them the drawable acquired before paint callbacks are
prepared; `winit`) from the same commit. From v0.52 SolidCraft's `egui-wgpu` no longer clamps
MSAA to what the device supports, so the desktop app picks its adapter itself: 4x on a hardware
adapter that meets WebGPU's baseline, else 1x (`apps/fieldcraft/src/main.rs`, `msaa_adapter`). `solidcraft-engine` comes without its default
`plugins` feature (from v0.42, a sandboxed WebAssembly plugin host on wasmtime): FieldCraft runs
command scripts and loads no plugin.

The pin decides which designs FieldCraft opens: SolidCraft's reader migrates every older design
format and refuses a newer one, and SolidCraft releases often raise the format. A design newer
than the pin reads (`fieldcraft_geometry::DESIGN_FORMAT`) fails with "this design was saved by a
newer SolidCraft (format N); this FieldCraft reads up to M. Update FieldCraft to open it" (#605:
FieldCraft 0.7.0 read up to format 21, SolidCraft 0.16.2 saves 27; #655: a FieldCraft on 0.16.2
reads up to 27, SolidCraft 0.17 and 0.18 save 28; the pin after 0.40.1 reads up to 55, which
SolidCraft 0.41.0 saves, and 0.42.0 saves 57; SolidCraft 0.50.0 saves 69, and the post-0.50.0 pin
reads up to 70 and dropped `.solvecraft` from `solidcraft_io::DESIGN_EXTS`; the v0.54.0 pin read up
to 77, which SolidCraft 0.54.0 saves, so it opened the designs of 0.51 and 0.52 that #1198 found
refused; the v0.57.0 pin read up to 81, which SolidCraft 0.57.0 saves, the v0.65.0 pin read up to 92, which SolidCraft 0.65.0 saves, the v0.67.1 pin read up to 95, which SolidCraft 0.67.1 saves, and the v0.72.0 pin reads up to 101, which SolidCraft 0.72.0 saves).

A newer pin can also name the same geometry otherwise: SolidCraft 0.16 names the pieces of a
split face from their history (`F9:face:4` became `F9:section`), so a model saved before names
faces, edges and vertices the design no longer has (0.17, 0.18.1 and 0.18.2 renamed none of the
corpus's and samples' faces, edges or vertices: #655). Opening a model or a design never lets that
pass in silence (`crates/engine/src/cmd/names.rs`): a stale face the model's mesh lies on is
found again where the mesh's facets tagged with it land on the new tessellation (all on one face
whose area agrees, no other tag's mesh there), its edges and vertices through the faces they
separate, and every definition and mesh tag follows, after the renamed definitions are checked
to read back from a file; anything else is refused. A name that still resolves but whose mesh
lies on another face is reported (`mismatched`); when that face is where it was and only its
number went to another (a STEP file has no names, so its faces are counted), the sets naming it
carry the reason (`Set::doubt`), and the check and every solve warn until they are defined again. The open lists
each rename (`renamed`, and the warnings the status line shows) and marks the model changed, so
it is saved deliberately; each definition still naming what the design lacks is listed
(`stale.references`) and asked to be picked again, and a remesh says which seeds and size
controls it could not apply.

A design that changed leaves the mesh as it was, and its elements are solved. The model keeps which bodies'
meshes are of an earlier design (`Model::old_meshes`): changed, which is told by comparing the body in both designs,
possibly changed, when the earlier design was not open, or gone from the design. The model's check
says so, and with it every solve on the mesh, until the body is meshed again or its mesh removed.
A model that was closed when the file changed is marked when it opens; what bodies the design had then is
read from the journal (`cmd::replace::meshed_from_design`).

SolidCraft v0.40's kernel (solidcore) names geometry otherwise, and FieldCraft adopts its names
without a migration: a full cylinder or sphere that truck made of two half faces is one face now,
and many faces of split bodies carry other names (the corpus bracket's frozen list lost 120 names
and gained 114). From 2874e78 a face made from other faces names them in brackets
(`F3:blend:F2:side:l3|F2:side:l4` is `F3:blend(F2:side:l3|F2:side:l4)`, `F2:inner:F1:+x` is
`F2:inner(F1:+x)`, and the edges and vertices that name such a face with it). Moving the pin to
`88f676138` also swaps `F5:bore:side:0#1` and `F5:bore:side:0#2` across split cells `Bracket.10` and
`Bracket.12` (12 edge/vertex names in `filleted-bracket-blocks.txt`, zero face base names lost).
Opening a model saved before applies the checks above: a stale name is
followed only where the model's mesh finds its face again unambiguously (one face, its area
within 5 %), and every other use is refused and listed to be picked again, never remapped by
guess.

Three checks keep the pin current:
- `crates/geometry/tests/design_formats.rs` opens every design in
  `crates/geometry/tests/designs` (the older fixtures and `solidcraft-<version>/`, each saved by
  that release) and checks that a later release's copy of a recipe gives the same bodies,
  volumes and face names as the older one.
- `crates/geometry/tests/design_names.rs` freezes every face, edge and vertex name of the split
  corpus bracket (`tests/names/`): a pin bump that renames anything shows the renames there, to
  bless once opening older models finds them again, or once the renames are adopted.
- The scheduled `SolidCraft compatibility` workflow (`.github/workflows/solidcraft-compat.yml`,
  daily and on demand) downloads SolidCraft's latest release, saves the same recipes with it
  into `solidcraft-latest/` and runs those tests. Red means a SolidCraft release saves designs
  this FieldCraft can't open (or opens differently): move the pin to that release, port the API
  changes in `fieldcraft-geometry`, add its designs as `solidcraft-<version>/`, and check the
  meshing corpus (`cargo xtask corpus`), the heavy tests and the oracle stay the same.

## Meshing pipeline

1. **Boundary surface.** SolidCraft tessellates each body with its analysis mesh path
   (`solidcore_tess::mesh`, not the display mesher): every face by constrained Delaunay in its own
   parameters to the chordal tolerance, shaped to a smallest angle of 25°, its edges sampled once so
   the faces share their nodes. Every triangle carries its B-rep face,
   so feature edges and face-based loads and BCs survive meshing. Faces of an opened design also
   carry SolidCraft's persistent names (`F2:side:l4`, from the feature and sketch curve that made
   them), so a load on a named face follows it when the design is edited and opened again.
   Bodies of components are placed in the world through their occurrences (one body per
   placement), as SolidCraft displays and exports them.
2. **Surface preparation** (`fieldcraft-mesh::surface`, `mesh.surface.check`). Weld the tessellation's per-face
   vertex copies (at twice SolidCraft's linear tolerance), check the surface is closed, manifold, consistently and
   outwardly oriented (voids inwards) and free of self-intersections (exact triangle–triangle tests), and find
   feature edges (face boundaries, sharp dihedral angles). Defects come back located by triangle, vertex and
   position.
3. **Tetrahedral meshing.** Bowyer–Watson Delaunay on Shewchuk's adaptive predicates (symbolic
   perturbation for degeneracies), boundary recovery by the robust constrained Delaunay method of
   Diazzi et al. 2023 (implicit Steiner points on indirect predicates, gift-wrapping facet
   recovery; `fieldcraft-mesh::cdt`, command `mesh.tet.generate`), so every boundary triangle and
   its B-rep face tag survives; rounding is repaired by flips (§5.1). Then the quality stage
   (`fieldcraft-mesh::tet`): a curvature-graded size field, edge-collapse coarsening, constrained
   Delaunay refinement with boundary points projected onto the B-rep faces and curves (exact
   surfaces from SolidCraft where analytic, the tessellation otherwise), ODT smoothing
   interleaved as in Tournois et al. 2009, the Klingner–Shewchuk 2007 improvement schedule
   against slivers, and tet10 with mid-edge nodes on the geometry. Every step is a checked local
   replacement, so the mesh stays valid throughout.
4. **Hexahedral meshing (the core).** Grid-based all-hex first, the one family that meshes any
   input validly. `fieldcraft-mesh::octree` (command `mesh.hex.octree`): a 27-tree over the part,
   refined by curvature, thickness and narrow faces, balanced and cut by the 3-refinement
   node-marking templates (Schneiders 1996, Ito et al. 2009) into a conforming grid; the core of
   grid elements inside the part (exact inside test) is cleaned to a manifold boundary; the part's
   patches, sharp curves and corners are mapped onto it (Gao et al. 2019); one padding layer and a
   pillow under each patch carry the boundary and capture every sharp curve; the foldover-free
   energy (Garanzha et al. 2021) with a growing fitting term moves the boundary onto the geometry
   while every element stays valid; the worst elements are improved, and every element is proven
   valid by the certified Bernstein Jacobian check (Johnen et al. 2013; Marschner et al. 2020)
   before the boundary quads are tagged with their B-rep faces. Where a stage fails the grid is
   refined there and the mesh rebuilt. The dual schemes of Livesu et al. 2021 (fewer elements,
   concave transitions) are the next upgrade of the transitions. Then hex-dominant by tet
   recombination (Pellerin et al. 2018), then polycube (DualCube labelling) for blocky parts;
   frame-field/integer-grid-map methods stay research.
5. **Structured hex and face meshing.** Faces get all-quad meshes on shared, prescribed edge
   nodes (`fieldcraft-mesh::quad`): transfinite interpolation for four-sided faces (Gordon and
   Hall 1973), and for free faces a half-resolution constrained Delaunay triangulation,
   recombination (Lee and Lo 1994) and one uniform split that lands on the boundary nodes, then
   smoothing and untangling; every quad is checked with exact predicates. One `SizeField` trait
   (`fieldcraft-mesh::size`) sets interior sizes and edge divisions, with even counts per loop.
   Mapped and swept hex build on these face meshes (`fieldcraft-mesh::hex`, `mesh.hex.generate`):
   the B-rep topology is recovered from the face-tagged surface; a body is extruded (straight
   multi-level sweep: the levels' outlines imprinted into one cross-section, its regions cut
   into blocks by the quadrilateral mesher's block rules (`shell::blocks`) before interval
   assignment, each region meshed by the quadrilateral shell mesher on the curve counts interval
   assignment gives, its curves held (mapped, submapped, ringed, butterflied or paved as the
   shell mesher plans it), then stacked), revolved (the same in a rotating
   frame), swept one-to-one through rings of linking faces (least-squares affine layers, Roca and
   Sarrate 2010), or mapped as a logical cube (Gordon and Thiel 1982); interval assignment
   couples the counts of shared curves. Nodes on analytic faces (`Shape::face_surfaces`) are
   exact, hex20 mid-edge nodes go onto the faces, boundary quads carry B-rep face tags, and the
   result passes the certified validity gate plus tiling and fidelity checks. A body no method
   fits gets each method's reason.
   Without geometry, `mesh.block`
   (`fieldcraft-mesh::block`) meshes one six-sided block from its eight corners and optional
   circular or elliptical edges by the same edge-based transfinite interpolation, as hex8, hex20,
   tet4/tet10 (Kuhn's six tetrahedra per cell) or wedge6, with grading; blocks join where their
   nodes coincide, face to face (mismatched divisions or kinds are refused), and their named
   faces, edges and vertices become geometry tags that sets select. It meshes the analytic
   shapes of the verification cases.
6. **Shell meshing** (`fieldcraft-mesh::shell`, `mesh.shell`). The faces of surface bodies (a
   midsurface model) or a solid's skin become tri3 shell elements: the bodies' tessellations are
   put together, stitched where two bodies' samplings of a shared edge differ, and the free edges
   that lie on another body's face are imprinted on it (T-junctions); then incremental isotropic
   remeshing (Botsch and Kobbelt 2004) splits, collapses, flips and relaxes to the target size
   with face boundaries, free edges and junctions as curves that only split along themselves and
   corners that stay, and Delaunay flips remove the needles left. Nodes go onto the exact faces
   (or their tessellation) and curves, so the mesh conforms across faces and bodies. Every
   operation keeps its triangles facing as before (exact predicates), and the finished mesh is
   refused if a triangle is turned over against its face or has no area seen from it. The reply
   measures the finished mesh (`shell::shell_quality`): quad and triangle counts, the spreads of
   corner angle, scaled Jacobian, warp and η, the share of regular interior vertices (d4) and
   the size efficiency τ, which the shell corpus freezes (Test corpus).
   A thin-walled solid becomes such a midsurface model with `geometry.midsurface`
   (`fieldcraft-geometry::midsurface`): SolidCraft pairs the faces of its walls and builds the
   surfaces halfway between them, joined where walls meet; FieldCraft names each after its wall's
   two faces (`mid:<a>&<b>`), puts them in the solid's place and reports each wall's thickness.
   The model keeps the walls by persistent face names, and the surfaces are built again whenever
   the design is opened, after the defeatures and partitions and before the face merges and
   splits.
   `shell::field` computes a cross (4-RoSy) orientation field over the whole finished mesh, across
   faces and bodies, for the aligned quad meshers to come (#1353): extrinsic smoothing (Jakob et
   al. 2015) on a multiresolution hierarchy, curve tangents as hard constraints, colour phases
   through `fieldcraft-parallel`, bit for bit the same on every platform and thread count.
   `shell::field::position` adds Instant Meshes' position field on the same hierarchy (curves
   as hard isolines, corners as lattice points), and `shell::lattice` turns it into a
   quad-dominant mesh (`"method": "field"`, option D of #1353): the lattice points of each face
   triangulated exactly in its conformal chart on the face's curve nodes (each curve first divided into equal segments of about the size, its nodes lattice points; points the field puts within half the size merged at their mean, a gap given its missing lattice point), paired into
   quadrilaterals (`shell::repair` pairs the triangles greedy pairing strands along short augmenting paths) and checked exactly; a face with no chart keeps its triangles, paired. The reply counts the triangles left by cause.
7. **Quality.** Scaled Jacobian, aspect ratio, dihedral angles; every generated mesh is checked
   for valid Jacobians and conserved volume before it reaches the model. Validity is one
   criterion shared with both solvers (`fieldcraft_model::admissible_jacobian`: normalized
   Jacobian above 1e-12): the gate proves it on the whole element, the solvers check it at their
   integration points, so a mesh the gate accepts is never refused by a solver.

## Model definition

`fieldcraft-model` holds the analysis model in no solver's vocabulary (the writers map it to
element names, cards and keywords):

- **Geometry tags.** Geometry is referred to by name only: a body and, inside it, the persistent
  name of a face, edge or vertex (`{"body": "Body1", "face": "F2:top"}`). A mesher tags what it
  makes: each element with the body (solids), face (shells) or edge (beams) it fills, each
  boundary element face with its geometry face, element edges with geometry edges, nodes with
  vertices (`Model::geometry_tag`, `tag_element`, `tag_element_face`, …; `mesh.tag` by hand).
  Replacing or removing an element drops its tags; a remesh clears them and writes new ones.
- **Sets** are defined by geometry names, explicit labels or both, and resolve against the
  current mesh into sorted nodes, elements and element faces. A face name also selects the pieces
  a kernel splits it into (`name#0`, `name#1`). Because the definition names geometry, a remesh,
  or an edit of the design followed by a remesh, keeps every set, section and load in place.
- **Element faces** are numbered per kind (`ElementKind::faces`): solids' faces are oriented with
  the right-hand normal pointing out; shells have a positive and a negative side.
- **Definitions** (materials, sections with their element formulation, reference points,
  couplings, boundary conditions, loads, steps) refer to each other by name. A reference must
  exist when it is made, and a definition still referred to (a load listed by a step included)
  cannot be deleted; what depends on
  the mesh is checked when the model is resolved.
- **Steps** list the boundary conditions and loads active in them. Nothing propagates from one
  step to the next.
- **Units** are a label (`mm-t-s-N-MPa`, …); numbers are never converted, and the check warns
  when a modulus, density or gravity is implausible for the chosen system.
- **Check and resolve.** `Model::check` lists errors and warnings, each naming its item (a set
  member not on the mesh, an element with no section or in two, a moment on solid nodes, a
  missing density for a frequency step, …). `Model::resolve` returns what writers and the solver
  read besides the definitions: every set resolved (each element then lies in exactly one
  section's set), the node label of every reference point, and every force, moment and traction
  as nodal values. It fails when the check finds an error.
- **Loads that keep their meaning on any mesh.** A force or moment on a set is a total by
  default: split by the consistent nodal weights `∫ N_i dA` of the set's faces (Gauss quadrature
  on each face's own linear or quadratic geometry), or equally over a set of nodes only. Applying
  it at every node is an explicit, mesh-dependent opt-in (`per_node`). A traction is force per
  area on faces. The expansion lives in `resolve`, so the deck writers and the solver share it.
- **Reference point labels** are stored with the point: chosen from the top of the label range
  when it is created, so remeshing or adding nodes and points never renumbers them.
- **Files.** A model deserializes by replaying its contents through the same checked methods the
  commands use, so a file cannot hold what commands would refuse.

## Implicit solver

`fieldcraft-solver` solves a model's linear static and frequency steps (`solve.static`,
`solve.frequency`; `solve.probe` reads the stored results), and its linear implicit dynamic steps
by Newmark's average acceleration and HHT-α (`solve.implicit_dynamic`, stored as an explicit
step's frames and histories). Methods and papers are cited in the module docs; ADR 0001 records
why the linear algebra is our own.

1. **System.** `Model::resolve()`; each solid section's elements take their material's
   elasticity matrix and the section's formulation (`fieldcraft_fem::element::ELEMENT_TYPES`, one
   row per element kind: tet4, tet10, wedge6, hex8, hex20); 2D sections (plane stress, plane
   strain, axisymmetric) take the 2D table (`fieldcraft_fem::plane::PLANE_TYPES`: tri3, tri6,
   quad4, quad8), chosen by the section kind, and the model then has two degrees of freedom per
   node: the 2D elements declare `ElementDofs::new(DofSet::PLANE)` (Ux, Uy) to the `DofLayout`. A 2D model
   lies in the XY plane (axisymmetric: x the radius, Y the axis; nodes on the axis are held
   radially), is loaded on element edges, and cannot mix with solids or couplings yet. Rod
   sections' rod2 and rod3 elements are trusses (`fieldcraft_fem::truss`). Point masses, rotary
   inertia and springs (`Resolved::masses`, `springs`, expanded per node by the model) assemble on
   the unknowns their nodes are given (`discrete::needs`, `discrete::dof_of`); dashpots are
   ignored with a warning (no velocities in static and frequency steps). Every reference point a
   coupling or a discrete element uses gets six degrees of freedom (translations, rotations) after
   the mesh's. Shell sections make quad4 (MITC4) and tri3 (MITC3) flat shells with a drilling
   rotation (`fieldcraft_fem::shell`; quad8 and tri6 shells are "not supported yet"), beam
   sections two-node Timoshenko beams with the profile's section properties and the section's
   orientation vector (`fieldcraft_fem::beam`); both declare `ElementDofs::new(DofSet::STRUCTURAL)`
   (`system::Structural`), so their nodes carry translations and rotations and the solids and
   trusses sharing those nodes add into the translations. Shells and beams need isotropic
   materials until material orientations exist, and are 3D only. The step's boundary conditions
   prescribe the kinds a node carries (rotations of solid-only nodes are ignored) and a coupled
   point's six directions; its loads become a load vector: forces, moments and tractions from
   `Resolved::nodal_loads`, forces and moments on coupled reference points, pressure as
   consistent face loads (shell faces too), gravity and body forces through the element shape
   functions (consistent forces and moments on shells and beams).
2. **Assembly** on the node graph (one dense block per node pair: 3 × 3 for solids, 2 × 2 in 2D
   models, up to 6 × 6 at shell and beam nodes; elements in label order, so sums are
   reproducible bit for bit).
3. **Ordering and elimination** (`constraints`). Nested dissection of the nodes by coordinate
   bisection. Couplings become linear constraint rows: kinematic = rigid link of each coupled
   translation to the point's translation and rotation; distributing = the point follows the
   least-squares rigid fit of the set's translations: over the set's faces the L2 fit with the consistent
   nodal weights (Zienkiewicz, Taylor & Zhu, *The Finite Element Method*, 7th ed., 2013, §6.6); over a set
   of nodes only, equal weights.
   Prescribed values and rows are eliminated master–slave in a fixed order, one dependent degree
   of freedom per row (the coupled node or the distributing point while it is free, else the
   largest coefficient), giving u = T_f q + T_p u_p; the reduced matrix T_fᵀ K T_f stays
   symmetric positive definite (no penalty, no multipliers). Free mesh equations follow the
   node order, reference point equations come last. Without couplings T is a selection and the
   numbers are those of plain elimination, bit for bit.
4. **Static solution.** Supernodal left-looking sparse Cholesky on the postordered elimination
   tree (the factor size is computed and capped before any value; subtrees and dense row tiles on
   threads with a fixed operation order, so the factor is the same on any thread count), reactions T_pᵀ (K u − f) (at nodes and at prescribed reference points, forces and
   moments), integration-point stresses extrapolated to the nodes and averaged, von Mises. Shells
   report section forces and bottom, middle and top stresses at their nodes (their top surface
   joins the nodal average), beams their end section forces; nodes report rotations and reaction
   moments. A zero pivot names the node or reference point and direction that can move freely.
5. **Frequency.** Shift-invert block Lanczos (block 6, full reorthogonalization) on
   K − σM, σ = 0 for a supported structure and slightly negative for a free one, so rigid-body
   modes come out at zero; mass-normalized shapes, participation factors and effective masses.
6. **Results** stay in the session per step, stamped with the session revision they were solved
   at; `Session::result` hands out only those of the current revision, so an edit makes them
   stale and undoing back to the solved state makes them current again.

Verification (`crates/solver/tests/verification.rs`, analytic only): displacement and traction
patch tests for every element and formulation (exact to round-off), cantilever tip deflection
against Timoshenko with convergence rates of the linear elements, Lamé's cylinder, Kirsch's
plate with a hole (Kt → 3), cantilever and free–free beam frequencies with six rigid-body modes.
`crates/solver/tests/plane.rs`: the 2D elements' displacement patch tests in plane stress, plane
strain and axisymmetry, uniform traction, a plane stress cantilever against Timoshenko with
convergence rates, Kirsch's plate, Lamé's cylinder in plane strain and axisymmetric, a rotating
disc (plane stress) and a rotating cylinder (axisymmetric) against Timoshenko & Goodier, masses
and rigid-body modes.
`crates/solver/tests/couplings.rs`: a block given a rigid motion through a coupled point
(kinematic and distributing), clamping through a coupled point equals clamping (static and
modes), tension through a distributing coupling against the equivalent pressure away from the
end, pure bending by a moment through a distributing coupling, torsion of a tube by a moment on
a kinematically coupled point (twist and shear stress). `crates/solver/tests/one_d.rs`: member
forces of determinate trusses (a plane Pratt truss, a space tripod) against the method of joints,
the three-bar truss, a rod3 constant-stress patch and a bar hanging under its weight, spring–mass,
skew springs, the two-mass chain, a bar with a tip mass and the torsional pendulum.
`crates/solver/tests/structural.rs`: membrane and bending patch tests of quad4 and tri3 shells
in a tilted plane, the simply supported plate under pressure against Navier's series (deflection
and first frequency), cantilever beams against Timoshenko (exact) and Euler–Bernoulli
frequencies, a portal frame against slope-deflection, solids continued by rods and skinned by
shells. `crates/solver/tests/benchmarks.rs` (published reference values, tagged with their
source, separate from the analytic gate): the Scordelis–Lo roof and the pinched cylinder.

## Finite cell solver

`fieldcraft-fcm` solves a linear static step of one body on a Cartesian grid laid over it, or
of several bodies bonded where they touch, each on a grid of its own (item 9 below), with
no volume mesh (the finite cell method of Parvizian, Düster and Rank; papers in the module docs
and in docs/solvers/literature.md, Part T). It takes the welded, watertight, face-tagged
boundary surface the meshers take, a material, supports and loads by face tag, a cell size and a
degree, and gives displacement and stress at any point of the part, the reactions of the
supported faces and the strain energy. `solve.static.grid` solves a static step of bodies of
the open design with it, held to each other by the model's bonds or, where it has none between
them, bonded where their faces are found to touch (`fieldcraft_fcm::touching`, on the
triangulations solved), in SI, and keeps the result as the step's,
sampled on the bodies' surfaces (docs/manual/structural/grid-static.md); the library keeps no unit, only a consistent
set.

1. **Grid** (`grid`, `reach`). Cubic cells over the bounding box. A cell a triangle reaches into
   is cut; a triangle in the plane between two cells belongs to the one on the material side.
   Both are signs of exact predicates (`fieldcraft_mesh::predicates`). Any other cell is inside
   or outside by its centre (`inside`: the winding number along a ray, with exact predicates
   and symbolic perturbation).
2. **Refinement** (`refine`, `space`; `Options::refine`, off by default). A cut cell across which
   the surface turns more than its degree resolves is divided into eight, with the cells across
   its faces, level by level. The cells of all levels carry one conforming basis by the
   multi-level hp method: a divided cell stays, its children are laid over it, and which
   functions are unknowns follows two rules that need no constraint at a hanging face. The
   degree is the same on every level. The limits, in cells a radius of curvature, are by degree
   and basis the coarsest at which the stress on a spherical cavity in tension is within 2 %
   of its closed form (`Options::TURN`, `Options::TURN_TRUNK`), asserted for the tensor
   product at degrees 1 to 5 and the trunk space at degrees 2 to 6 (`tests/turning.rs`);
   higher degrees take the limit of the highest of those.
   The cut cells the levels ran out on are counted (`Stats::turning_cells`).
3. **Basis** (`legendre`, `space`). Integrated Legendre polynomials of degree p, as the tensor
   product or the trunk space; the modes on a shared vertex, edge or face of the cells of a
   level are one unknown. Cells outside the part carry none.
4. **Cut cells** (`exact`, `moments`). The material in a cut cell is a polyhedron. Its Legendre
   moments are integrated over the triangles in the cell by the divergence theorem, exact for
   the triangulated body to rounding, and every cell matrix follows from the moments by sum
   factorisation. A cell that this does not decide with certainty (its highest corner on the
   surface, a volume that comes out below nothing or above the cell's, pieces of material that
   cannot be told apart, or a triangle that owns no piece of the cell and adds to its sums) is
   left to a quadrature that splits the cell where the surface and its edges cross, with an
   octree where the surface is curved, of depth `Options::depth` less the cell's level
   (`grid`); `Stats::exact_cells` counts the others, and `Stats::depth_limited_cells`
   the cells whose octree stopped at its depth with the surface still curved. The volume
   outside the part is given a small fraction of the material's stiffness, raised and
   reported (`Stats::fictitious`) when a nearly incompressible material needs more.
5. **Islands** (`islands`, `space`; `Options::separate`). A cell that holds material in separate
   pieces (the two sides of a gap narrower than the cell) is laid over itself once per piece,
   each with shape functions of its own, and two cells share the functions of the face between
   them only where material goes on through it, so two neighbouring cells that hold the two
   sides of a gap between them are told apart as well. Whether it does is decided exactly at a
   point of the face: that the point is one of the face, lies on no triangle of the surface
   and is inside the part. The point is looked for from the edges in which the surface meets
   the face, in rounded arithmetic that decides nothing; that search has a cap on its work in
   each face and refuses the solve when it is used up. A gap is as wide as the pieces of
   surface of its two sides that face each other are apart, so a wall that goes on from one
   cell into the next is none. Where a gap ends, the cells that still hold its two sides
   together are divided (`Options::gaps`, `Stats::gap_cells`), no further than the finest
   level the options allow; when a limit is reached with those cells, the step is solved
   with a level less, and `Stats::dropped_gap_levels` counts the levels given up. A
   piece connected to nothing leaves the system singular: the step is then solved with the
   pieces joined, and `Stats::joined` says so. A piece of surface that bounds no material its
   cell can tell goes with the cell's largest piece, or with its only one, and is counted
   (`Stats::unplaced_pieces`), and a support or a load on it is refused; the search for the
   widths of gaps has a cap on its work in each cell (`Stats::unmeasured_cells`), and a cell
   with more sheets of surface than the sums of one cell are kept for is refused (a cap on
   memory, by the degree), as is one in which the quadrature's lines between the sheets use up
   the cap on their work.
6. **Supports and loads** (`cell`). A cell face is not a face of the part, so a prescribed
   displacement is imposed weakly by Nitsche's method on the face's own triangles, with the
   parameter of each cell from that cell's eigenvalue problem, and checked by a factorization
   to exceed the eigenvalue. Pressures, tractions and forces are integrated over the face's
   triangles, gravity over the material.
7. **Solution** (`solve`; `Options::solver`). Assembled cell by cell in a fixed order into
   `fieldcraft-solver`'s sparse matrix, ordered by its nested dissection of the cells
   (`ordering::element_dissection`) and factored by its Cholesky; the caps on cells and matrix
   entries refuse a model that would not fit. A system whose factor would have more entries
   than its cap is iterated on instead (`Solver::Auto`, the default; `Solver::Factor` refuses
   it as before, `Solver::Iterate` iterates whatever the size; the parts of an assembly are
   one system and are given the same choice):
   - **The elements' own unknowns are taken out** (`condense`): a function that reaches one
     element alone couples with that element's functions only, so its unknowns are eliminated
     element by element, exactly (static condensation), in the matrix that is there.
   - **Conjugate gradients on the rest** (`iterative`), preconditioned by an additive Schwarz
     method of two levels (`schwarz`): the linear functions of every level of the grid,
     factored sparsely, and one dense block for the elements around every vertex, with the
     functions that reach nothing outside them. The blocks are read from what the functions
     reach and not from the grid, so divided cells, cells laid over themselves at a gap and
     the pairs of cells a joint couples have blocks by the same rule.
   - **The stop.** From the tenth step on, the last ten terms γ (r, z) of the iteration are
     summed after every step: their sum ν is the squared energy norm of the error ten steps
     back, less that of the last iterate, and the sum ξ of all of them is the energy of what
     the iteration has found so far, in the stiffness of the system the own unknowns are
     taken out of (the whole system's energy, fictitious stiffness and the terms of supports
     and joints included, less what the loads on the own unknowns store in their elements
     alone). The iteration stops at
     ν ≤ η² ξ (Arioli's criterion, with the sums of Strakoš and Tichý). In exact arithmetic ν
     is a lower bound of the squared error ten steps back, and close to it where those steps
     took most of it away; of the error that is left it is an estimate and no bound. In
     floating point it is an estimate of both: the identity behind it then holds with two
     rounding terms of unknown sign, which their theorems bound where the rounding unit times
     the condition number of the system, and times that of the preconditioner, each with a
     factor that grows with the unknowns, is small. ν is then a good estimate of the error
     ten steps back where those steps took most of it away and while it is well above the
     second of those terms (`iterative` states the conditions, and that they are not
     checked).
     η² is the fictitious stiffness of the step, the smallest of several bodies', and the
     one a step has when none is asked for where that is larger: on cut cells that stiffness
     adds an error of the order of its square root in the energy norm (Dauge, Düster and
     Rank), and the iteration is taken that far.
   - **The cap.** The iteration may take as many steps as cost the multiplications W of
     factoring its own system, counted symbolically (`cholesky::work`); a step costs the
     entries of the matrix that a product reads and twice those of the preconditioner's
     factors. One that has not stopped by then gives way to that factorization
     (`Stats::refactored`), or to a refusal where its factor does not fit. The worst case is
     therefore the setup (condensation, and the block and coarse factors, whose entries count
     against the cap) plus about 2 W plus the recovery of the own unknowns, not one
     factorization's work. No constant is measured. A small system gives way readily: its
     factorization is little work.
   - **Singular systems** are refused as on the other path: by the elements' own unknowns, a
     block or the coarse level failing the factorization's pivot tolerance (the rigid motions
     of a part that nothing holds are linear, so the coarse level finds them), or by a
     direction without stiffness in a step. The two paths do not test the same thing: each
     takes an unknown against those it eliminated before it, in its own order, so either may
     refuse a system the other solves.

   Everything is summed in a fixed order, so the iterated solution is the same bit for bit on
   any number of threads. `Stats::iterated`, `Stats::iterations` and `Stats::iteration_error` say
   how it went.
   For a scalar problem on fitted grids the preconditioned condition number, and with it the
   steps, is bounded whatever the cells and the degree (Pavarino 1993; the constant is not
   known). No such bound is claimed here for elasticity or on cut cells: what is said of
   them is what the tests find. `Stats::iteration_condition` is the iteration's own estimate
   of that number (from the Lanczos coefficients of its steps, at most the number itself) and
   `step_bound` the steps Chebyshev's bound allows at a condition number. At the estimate
   that count holds of the run the estimate came from whatever the preconditioner, so the
   tests that hold the steps to it check the estimate; the small systems whose condition
   number is computed densely are held to the count at that number, which is a bound. The
   condition number grows where a wall is many times thinner than its cells, with a nearly
   incompressible material and on divided cells (`tests/iteration.rs`). `Stats::load_work`
   (uᵀf, the system energy the stop is about) and `Stats::factor_error` (the energy error
   rounding left in a factored solution, by one step of refinement) let the two paths be
   compared on what the stop controls. At degree 1 every function is linear, the coarse level
   is the whole system and the iteration saves nothing; at any degree the coarse level's
   factor grows as that of trilinear elements on the same cells does, and counts against the
   same cap.
8. **Rounds that follow the solution** (`solve`; `Options::adapt`, off by default). Each round
   divides the cells that carry a share of the indicator's sum (the strain energy of what the
   functions of the highest degree alone carry in a cell, or the cell's whole strain energy
   where that is less, and at degree 1; Dörfler's marking with the share one half) and solves
   again, taking the integrals of the cut cells it leaves from the round before. A round that
   would be too large or could not be solved is left out and the solution before it stands
   (`Stats::left_out`); the rounds also end when no cell is left to divide, and when one has
   changed the strain energy U by so little that √|ΔU / U| is no more than `Options::settle`.
   That is an indicator of how far the round moved the solution, from the energies alone: it
   would be the change in the energy norm relative to the solution if both rounds were
   Galerkin solutions of one form in nested spaces, and here the form changes with the cells
   (a divided cut cell is integrated anew, and the parameter of a weak support is each
   cell's own). `Stats::rounds` says how many were solved and `Stats::settled` is ΔU / U of
   the last one.
9. **Several bodies** (`bonds`; `solve_assembly`). Each body is put on a grid of its own, with
   its own cell size and degree, and its cells are sorted, divided and integrated as one
   body's are (items 1 to 6). A `Bond` names faces of two bodies. Where they touch, the two
   displacements are made equal weakly by Nitsche's method for an interface, with the traction
   taken from one body alone, the one with the smaller shear modulus: its cut cells get the
   terms a support of every component would give them, with one parameter (twice the value
   taken for the largest eigenvalue of the cell's own problem, as for a support) for all that
   holds them, and the bond adds the blocks that couple the
   two bodies' functions. Where the faces touch is found from the pieces of surface the cells
   own. A piece of the one body and a piece of the other meet in the polygon of the first
   that the second covers when it is seen along the first's normal, where it faces the first
   and is within the bond's tolerance of its plane. A polygon lies in one cell of the first
   body, and the piece it is under in one cell of the second, so both bodies' functions are
   polynomials on it; it is integrated by a rule that is exact for their products. Where
   the two faces lie on each other the bond therefore adds no error of its own to a constant
   stress: it goes through to rounding where no cell holds anything fictitious, between any
   two grids. Where they are apart within the tolerance they are bonded as one surface, which
   is wrong by the distance between them (for the facets of one curved face, by what the
   triangulations are). The unknowns of all
   bodies are ordered together, the pairs of cells a bond couples counted as elements, and
   factored as one matrix; a body that only bonds hold needs no support of its own, and one
   that nothing holds is refused by name. Also refused: a bond whose faces do not touch, a
   bond that finds a support or a load where they do (the traction is continuous there only
   when nothing else acts), and a tolerance above the smallest cell of either body.
   `Assembly::areas` has the area each bond joins. A bond may let the two slide on each other
   without friction instead (`Grip::Sliding`): only the component across the faces is made
   equal, with the traction along the normal, and the cells get the terms of a support of
   that one component. Such a joint pulls as well as it pushes (the bodies do not part), and
   bodies that supports and joints leave free to slide or to turn are refused before the
   solve, with how many rigid motions are free, the bodies that can move, and how they do in
   one of the motions: bodies that a bond holds together move as one, and the rigid motions
   that no restraint resists are the null space of a matrix of six rows for each such group,
   found by a Cholesky decomposition with complete pivoting. The normal is that of the
   triangles of the body whose traction is taken, or, where either of the two faces is named
   by `Part::curved` with the cylinder, sphere, cone or torus it lies on, that surface's at
   every point: across its facets a pin could not turn in its hole. Such a face is integrated
   point by point, in the cells and between the bodies by one rule; a surface whose numbers
   cannot be is refused, and that the face lies on it is not checked. An assembly has neither
   the rounds of item 8 nor what one body's solve falls back on (fewer levels where gaps end,
   the pieces joined): it is refused with the limit, or as singular; the fictitious stiffness
   is raised for every body as for one.

The stress at a point is the derivative of the polynomial of the cell that holds it (a point
on the plane between two cells is read in the first of them whose material reaches it, and in
the first that holds it where the material of neither does), least
accurate on the boundary of the part and in a cell that holds little material
(`Solution::material_fraction` tells how full the cell at a point is, or the piece of material
the point is in where the cell holds several). The statistics of every solution tell of a
raised fictitious stiffness, pieces joined, a round left out, an iteration that gave way to
the factorization, the cells that still hold a gap's
sides together over more than twice the widths asked for, the levels where gaps end that were
given up for size, the pieces of surface put with a piece of material on a guess, the cells
whose gaps were not all measured, the cut cells the levels of `Options::refine` ran out on,
and the cells whose octree stopped at its depth. They do not tell of split points merged in a
cell left to the quadrature.

Verification (`crates/fcm/tests`): patch tests, exact but for the fictitious stiffness
(`patch.rs`, `hydrostatic.rs`);
Lamé's cylinder with the measured orders of convergence, h^(p+1) in the displacement and h^p in
the stress (`lame.rs`); NAFEMS LE1, MacNeal–Harder's cantilevers and thick cylinder and
Kirsch's plate against their published targets, within the tolerances the oracle's cases of the
same problems have (`benchmarks.rs`); the stress at a hole and at the fillet of the oracle's
bracket over six positions of the grid (`hole.rs`, `bracket.rs`); every part of the meshing
corpus under its own weight, for the volume and the reaction (`corpus.rs`). With divided cells:
the cells a radius a degree needs, on a spherical cavity in tension against Goodier's closed
form (the tensor product at degrees 1 to 5, the trunk space at 2 to 6) and, at degrees 3 and 4,
on Lamé's tube and hollow sphere (`turning.rs`); the orders at which the levels at curved faces
and the rounds that follow the solution converge, by their unknowns (`lame.rs`); Kirsch's plate, LE1 and the bracket's fillet within the oracle's
tolerances on coarse grids divided at the curved faces; a fork pulled by one prong, whose
other prong stays free (`gap.rs`); and a sheet metal tray with open corners, which has no
reference and is checked for what must hold without one (`tray.rs`). Bonded bodies: the patch
test through a bond between unlike grids, degrees, bases and materials, with divided cells at
the bond as well, and the load a bond carries into the support behind it (`bonds.rs`); a
compound cylinder of two tubes against its closed form, with the orders of convergence
through the bond (`compound.rs`). Bodies that slide: a bar of unlike materials pulled through
a joint, each block as narrow as its own Poisson's ratio makes it (`bonds.rs`); a block
pressed along a joint that leaves the one beneath it alone, a uniform pressure through a
joint inclined to both grids, a pin that slides along its hole and, held along the hole
alone, is refused as free to turn in it, and a plate that turns on its pin as a lever, of
which the pin takes none of the turning (`sliding.rs`); two tubes that slide across a
cylinder against the compound cylinder's closed form, with the orders of convergence through
the joint (`compound.rs`). Bodies left free: the rigid motions that supports and joints leave
blocks, bonded and sliding, a body on a cylinder and one on a sphere (the unit tests of
`bonds/free.rs`). The iteration: the patch test, on cut cells within the tolerance the
factorization is held to and on grid planes within the square root of the fictitious
stiffness, a system whose factor does not fit, the same bits on one, two and seven threads,
and a block that nothing holds refused (`patch.rs`); Lamé's tube against the factorization
of the same step (`lame.rs`); the patch test through a bond and a joint between unlike grids
(`bonds.rs`); the steps over three sizes of a grid and degrees 2 to 5, the strain energies
of both paths on one step, a step whose factor does not fit the limit FieldCraft ships with,
and the steps of thin plates, a nearly incompressible material and divided cells, some of
which give way to the factorization (`iteration.rs`).

## Explicit solver

`fieldcraft-explicit` integrates a model's `explicit_dynamic` steps in time (`solve.explicit`;
`solve.history` and `solve.probe` read the stored histories and frames). Methods and papers are
cited in the module docs and in docs/solvers/literature.md (Parts H and J). Both structural solvers
number their degrees of freedom with `fieldcraft_fem::DofLayout` (docs/manual/structural/elements.md).

1. **System.** `Model::resolve()`; hex8 sections with reduced integration become one-point
   uniform-strain hexahedra with Flanagan–Belytschko hourglass control, plane-stress, plane-strain,
   and axisymmetric (without twist) quad4 sections (reduced integration) become one-point 2D
   quadrilaterals with 2D hourglass control, plane-stress, plane-strain, and axisymmetric tri3
   sections become constant-strain 2D triangles, shell sections (`quad4` reduced integration and
   `tri3` full integration) become 6-DOF structural shells (`ExplicitShell` with Gauss–Legendre
   thickness integration of at least 2 points, corotational `SO(3)` nodal triads, Hughes–Brezzi
   drilling, and Flanagan–Belytschko hourglass on `quad4`), tet4 sections Bonet–Burton average
   nodal pressure tetrahedra (`fieldcraft_fem::uniform` holds their kinematics), rod2 and rod3
   trusses, and 2-node Timoshenko and Euler–Bernoulli structural beams (`beam2`) with nodal
   rotational degrees of freedom (`discrete`, `beam`, and `shell`). Point masses and diagonal 3D
   rotary inertias add to the lumped mass; translational and rotational springs and dashpots (on
   the previous half increment's velocity) add internal and viscous forces and their own stable
   increment. Other element kinds and formulations, couplings, reference points, off-diagonal
   rotary inertia, plastic/eroding/orthotropic shells and beams, and shell contact return "not
   supported yet". Masses are row-sum lumped (with 3 × 3 rotary inertia tensors at rotational
   nodes; shells contribute `ρ t max(t²/12 + e², A/12) a_i` isotropic rotary inertia). A
   zero-valued boundary condition holds a degree of freedom; a displacement or rotation value is
   reached at constant velocity over the step. Force and moment loads follow optional amplitudes or
   act in full from the start. The step lists initial velocities and fixed rigid planes (with
   friction) by set.
2. **Time step.** Each element's highest frequency is bounded in closed form (exact for a cube);
   the increment is the step's scale (0.9 by default) times the smallest element increment with
   Wilkins' bulk-viscosity correction, recomputed every increment. A beam or a shell adds the
   squared bound of the springs on its nodes to its own, as both act on the same degrees of
   freedom. The ten controlling elements are reported; a step that would need more increments than
   its cap is refused before it runs.
3. **Integration.** Central differences in the half-step form, elements in label order, no
   parallel reductions (bit-for-bit repeatable). Rigid walls and prescribed degrees of freedom are
   kinematic velocity constraints whose impulses are the reactions.
4. **Energy account.** Kinetic, internal (stress work), hourglass, bulk viscosity, external and
   constraint work, and their balance; a run warns when the balance is off by more than 1% of the
   largest energy or the hourglass energy exceeds 10% of the internal energy.
5. **Results.** Histories (energies, momentum, constraint force/moment, chosen nodes' translation
   and rotation) at the history interval and field frames (displacement, velocity, rotation,
   angular velocity, element stress and strain, and shell section forces/surface stresses) at the
   output interval, capped in size (the cap counts the rotations, the beams' end forces and the
   shells' section forces and stresses); kept in the session like the implicit results.

6. **Large deformation and materials (X2).** With `nonlinear_geometry` (the default) the
   elements are updated Lagrangian: strain and spin increments on the midpoint configuration,
   forces on the current one (hex8 gradients in closed form, `UniformStrain::hex8_deformed`). The
   material state (stress, back stress, strain, stiffness hourglass forces) is rotated with the
   Jaumann rate (Hughes–Winget) or the Green–Naghdi rate (Flanagan–Taylor), `fem::rotation`;
   materials are hypoelastic or J2 plastic (bilinear isotropic/kinematic, hardening table,
   Johnson–Cook with adiabatic heating) by radial return with Johnson–Cook damage,
   `fem::plasticity`. Elements whose damage reaches 1 or whose plastic strain reaches the
   material's erosion strain are eroded (reported with their energy; their nodes keep mass and
   momentum). The energy account adds the plastic work and the eroded energy.
7. **Contact (X3).** The model's contacts (`interaction.contact.*`) become interfaces before the
   elements are built (nodes that start inside a surface are moved onto it or refused):
   segment-to-segment penalty contact both ways (projection, polygon clipping and quadrature over
   each pair of facing faces), a bucket-grid search every increment in parallel by faces, a
   penalty per area from the masses and the stable increment that never shortens it, and Coulomb
   friction by a return map at the secondary nodes; rigid walls take Coulomb impulses. The contact
   forces join the equations of motion beside the external ones, their work and the friction
   dissipation join the energy account, and each contact's peak force, first and last contact,
   deepest penetration and friction are reported (docs/manual/structural/contact.md).

Verification (`crates/explicit/tests/verification.rs` and `large_deformation.rs`, analytic
only): stress waves in hex8 and tet4 bars (front at c·t, σ = ρ c v, work input), a bar striking a
rigid wall (contact time 2L/c, rebound speed, plateau force ρ c v₀ A), the energy balance,
bit-for-bit repeatability; Dienes' simple shear for both rates, a stressed element turned rigidly
by 90°, the J2 uniaxial curve and unloading at large strain, damage failure at the fracture
strain, and the Taylor bar against Taylor's 1948 estimate; `crates/explicit/tests/shells.rs`: 3D shell
(`quad4` and `tri3`) rigid translation and 135° SO(3) rotation objectivity (flat & warped),
membrane and bending patch tests (with offset and thickness points), Navier simply-supported plate
static deflection and fundamental frequency, Scordelis–Lo roof benchmark, moments/rotary
inertia/rotational springs/mass scaling, mixed solid+shell determinism and refusals;
`crates/explicit/tests/one_d.rs`:
spring–mass period, damped decay rate and period, a dashpot alone, two masses on a line spring,
waves in rod2 and rod3 bars; `crates/explicit/tests/contact.rs`: colliding bars, sliding
blocks under constant and decaying friction on a rigid wall and on a plate, the contact patch
test, Hertz's sphere impact, a free body untouched by general contact, initial penetrations and
thread-count independence; in the engine (`solve.rs`), a
cantilever's free-vibration period against `solve.frequency` and end-to-end explicit shell
commands (`explicit_shell_through_commands`).

## Lattice Boltzmann solver

`fieldcraft-lbm` solves a model's fluid steps (`solve.fluid`; `solve.probe` reads velocity,
pressure and temperature at points and wall force and heat histories). Papers are cited in the
module docs and in `docs/solvers/literature.md` (Part I).

1. **Model.** A fluid material (density; a Newtonian viscosity or a shear-dependent one — power
   law, Carreau–Yasuda, Cross, or Cross-WLF, which also follows the temperature — that each
   cell relaxes with at its own shear rate, `rheology`; conductivity and specific heat for heat), a fluid domain (box, cubic cell spacing, a condition on each box face: wall,
   moving wall, slip, velocity inlet with a uniform or parabolic profile, pressure outlet,
   periodic pair; obstacle bodies and moving-wall conditions on their named faces; initial
   velocity; body acceleration; optional `thermal` settings: the initial temperature, a thermal
   condition per box face and per named obstacle face — held temperature, heat flux or
   adiabatic — gravity with the expansion coefficient for buoyancy, and the obstacles that
   conduct heat, each with its material and power) and a fluid step (end
   time or steps, optional time step, frames, the collision operator, the TRT parameter Λ).
   Deck writers refuse fluid steps.
2. **Setup.** Lattice units from the spacing, the time step and the density. Without a given
   time step the solver keeps the characteristic lattice velocity at 0.05 and τ ≤ 1. A lattice
   Mach number above 0.3, τ below 0.505 or a lattice acceleration above 0.01 is refused with the
   numbers and what to change; caps on cells, steps, cell updates and frame memory are checked
   before anything is allocated. With heat, the scalar relaxation time follows from the
   diffusivity k / (ρ c) in lattice units (refused below 0.505, warned above 2) and a flux on an
   inlet, outlet or periodic face is refused.
3. **Grid.** The engine triangulates each obstacle body (or takes an imported surface) and
   prepares its `BoundarySurface`; cells whose centres have a positive winding number are solid,
   decided with exact `orient2d`/`orient3d` and one symbolic perturbation, so faces through cell
   centres and lines through edges are classified consistently.
4. **Stepping.** TRT collision (or, per step, the recursive regularized collision that stays
   stable as τ approaches ½, `docs/manual/fluid/collision.md`) with Guo forcing in place; pull streaming as one shifted copy per
   direction with per-link rules for the cells next to walls and box faces; Zou–He on inlet and
   outlet layers, or on a convective outlet the unknown populations updated by a convective
   outflow condition and each cell held at the face's pressure (Zou–He where the flow comes back
   in); a cell on the edge of two open faces belongs to one of them (velocity faces first).
   Wall links give the momentum exchanged with every box face and B-rep face (the face of the
   triangle nearest the link). A non-positive density or a lattice speed above
   0.5 stops the run with an error. With heat, a D3Q7 scalar lattice (weights ¼ and ⅛,
   c_s² = ¼) steps after the flow on the same links: it is advected by the cell velocity and
   diffuses with the antisymmetric relaxation time of its two-relaxation-time collision, whose
   Λ_T is fixed so that its walls and steady temperatures do not depend on that time (#629); held temperatures are anti-bounce-back, adiabatic
   faces bounce-back, a flux is added to the bounced population; velocity inlets carry the
   held temperature in at the cell's velocity, pressure outlets copy their neighbour. The heat
   crossing every wall link is summed per face as the flow's force is. The temperature feeds
   back through a per-cell Boussinesq force −β (T − T₀) g. Conducting obstacles carry their own
   temperature on their cells (`conduction.rs`): finite-volume conduction with harmonic-mean
   face conductivities per axis, explicit and sub-cycled, their power spread over their cells,
   the heat they give a held or flux box face counted as that face's;
   each D3Q7 link from the fluid into one is an anti-bounce-back at the interface temperature of
   the two half cells in series, and the heat it takes from the fluid goes to the solid cell,
   so heat is conserved to round-off; that heat is affine in the solid's temperature and taken
   point-implicitly, which keeps the coupling stable for any heat capacity. A run to steady state scales the solids' heat capacity
   down to the smallest the lattice allows (the steady temperatures do not depend on it). The
   GPU backend steps the conducting cells too (single precision, checked against the CPU).
   Fan and porous zones also run on the device: the same implicit half-force velocity,
   curve feedback before each collision, and optional zone flow/pressure histories. Zone
   ownership, headers, curves and the fans' cell lists follow the flags in their buffer,
   keeping the storage binding count ([GPU](manual/fluid/gpu.md)).
5. **Results.** Frames of velocity, gauge pressure and (with heat) temperature per cell (single
   precision), force and heat histories per wall and the fluid mass, in model units, stored
   per step like the implicit results. Each conducting solid's peak temperature is read from
   the frames (the last one when the run reached steady state, else the hottest of them) and
   checked against its optional temperature limit (`FluidResult::components`).

The regularized collision has its own analytic and benchmark checks
(`crates/lbm/tests/regularized.rs`, and both collisions in the porous, fan, natural convection,
lid-driven cavity and Schäfer–Turek cases; `docs/manual/fluid/collision.md`).

Verification (`crates/lbm/tests/verification.rs`, analytic): plane Poiseuille exact to round-off
with Λ = 3/16 and second order with Λ = 1/4; Couette exact with the wall shear μU/H; Taylor–Green
decay second order; Poiseuille in a staircase pipe; Stokes drag of a simple cubic sphere array
against Hasimoto (1959); a parabolic-inlet, pressure-outlet channel against Poiseuille; mass
conserved to round-off; bit-for-bit reproducibility. `crates/lbm/tests/thermal.rs` (heat):
linear conduction between held plates to round-off; a flux wall against q H / k and the wall's
heat balance; an inlet temperature carried through a plug flow; a periodic blob that keeps its
total and returns after one lap; (ignored, minutes) the de Vahl Davis cavity at Ra 10³ and 10⁴
against the published Nusselt numbers (both within 0.1 %). `crates/lbm/tests/conjugate.rs`
(conjugate heat transfer): a composite wall in series to round-off (orthotropic too); a
heat-generating slab at second order with its whole power reaching the plates; a heated wall
under a channel flow against the conduction profile; a heated block in a channel conserving
heat every step to round-off; a slow solid scaled for steady state landing on a long run's
temperatures; the heat-generating slab's peak passing and failing limits either side of it; House, Beckermann and Smith's cavity with a centred conducting body (conduction
limit every run; Ra 10⁵, ignored: +0.5 % on 48 cells, converging at second order to −0.22 %
extrapolated); Rayleigh's square array of cylinders against the Perrins series (conducting
rods within 0.3 %, insulating ones a first-order staircase error, −0.85 % on 64 cells); a
low-capacity solid with strong links stable at τ_T = 0.52; a two-layer wall with a thermal contact
dropping q R across it to round-off, and the heat across a contact conserved every step. `crates/lbm/tests/benchmark.rs` (ignored, published
reference values): Schäfer–Turek 2D-1 and 2D-2, the lid-driven cavity at Re 100 (Ghia et al. 1982).

## Commands

Every user-visible action is a `CommandSpec` in `crates/engine/src/cmd/<area>.rs` with a JSON
form. `Session::execute` clones the model, runs the command under `catch_unwind`, and restores
the model on an error or a panic; commands that changed the model are journalled, so the
journal replays as a script. Each journalled command is also an undo step (the state before it):
`edit.undo` restores that state and moves the command off the journal onto the redo stack,
`edit.redo` puts it back, so the journal always rebuilds the current model. History is bounded by
step count and by an estimate of the memory the kept states hold (oldest steps go first).
Commands of kind `Session` (`file.*`, `edit.*`) are never journalled. `file.save` and `file.open`
write and read `.fc` files; the desktop app autosaves unsaved work for `file.recover`.

Each command lists what it cannot run without (`requires`: an open design, geometry, a mesh, a
material, a step, a result, …; `crates/engine/src/requirement.rs`), next to its id. A requirement
is a real prerequisite, never a workflow order. `Session::execute` checks them first and fails
without doing anything, naming each missing piece and the toolbar entry that provides it ("Needs
a material — Properties › Material"). The desktop UI reads the same check
(`Session::availability`, a few counts, evaluated every frame) to grey ribbon buttons, command
search results and Solve, with the same text as their tooltip.

## Test corpus

Meshers are measured on our own parts (`docs/adr/0001-libraries.md`, test geometry). Each part is
a SolidCraft command script in `tests/corpus/<name>/recipe.json` (the file `solidcraft-cli run`
takes, plus a `corpus` object with its categories and, when it has one, its closed-form volume)
with a one-line `README.md` (a part of surface bodies, category `midsurface`, gives its
closed-form area instead); analytic shapes (sphere, torus, cylinder, thick-walled pipe, plate
with a hole) are generated in code. `fieldcraft-testkit` runs a recipe in SolidCraft's engine,
saves the design and opens it through `open_design`, the path a person's design takes, so no
geometry is stored. `cargo xtask corpus` (a release build of the testkit's `corpus` binary)
builds every part, tessellates it and runs each stage of `fieldcraft_testkit::runner`, writing
docs/meshing/corpus.md. A mesher joins by implementing `runner::Stage` (its columns, the measures
it freezes, and a run over the part's tessellated surfaces) and adding itself to
`runner::stages()`; a stage runs on solids or, when it says so (`Stage::surfaces`), on the
midsurface parts, which `mesh.shell` meshes through the engine with triangles and with
quadrilaterals (the page's second table). Each part's outcomes and measures are frozen in
`tests/corpus/<name>/fixture.json` (`fieldcraft_testkit::fixture`, the oracle's format), and every
tet mesh is checked against validity invariants on the test side (`fieldcraft_testkit::validity`);
the heavy test `corpus_matches_its_fixtures` makes the corpus a regression gate in the monthly heavy run.

## Verification oracle

`tests/oracle/<case>/` holds the verification and validation cases (docs/verification.md): our
own model of each problem as a command recipe (`recipe.json`, optionally a SolidCraft
`design.json`), its cited reference values with tolerances and reasons (`expected.json`), and our
frozen results (`fixture.json`). `cargo xtask oracle` runs the testkit's `oracle` binary
(`fieldcraft_testkit::oracle`): one `Session` per case, quantities read by JSON pointer from step
outputs or commands such as `solve.probe {"at": [[x, y, z]]}`, compared with the reference and the
fixture; it writes docs/oracle.md. CI runs it as its own job.
