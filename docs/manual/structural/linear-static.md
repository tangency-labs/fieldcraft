# Linear static analysis

`solve.static` computes the small-displacement equilibrium K u = f of a static step: the
displacements and rotations, the reactions at the prescribed degrees of freedom and coupled
reference points, and the stresses at the integration points and averaged at the nodes. It
serves solids, 2D continua, shells, beams, trusses and discrete elements in one mesh. Constraints
and prescribed values are eliminated by transformation, the reduced system is ordered by nested
dissection and solved by a supernodal sparse Cholesky factorization, deterministic on any number
of threads.

| | |
|---|---|
| **Commands** | `solve.static` (and `solve.run`); `solve.probe`, `results.contour`, `results.reactions`, `results.beam.diagram`, `results.beam.show`, `results.beam.stress`, `results.beam.section`, `results.export.vtu`, `results.export.csv` |
| **Step procedure** | `{"type": "static"}`; `{"type": "coupled_temperature_displacement"}` is solved by the same command ([Heat transfer](heat-transfer.md)) |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | isoparametric displacement elements (Zienkiewicz, Taylor & Zhu 2013; Hughes 2000); master–slave elimination of constraints (Cook et al. 2002, §9.2); nested dissection (George 1973); supernodal Cholesky (Ng & Peyton 1993) |
| **Verified by** | patch tests, `cantilever-*`, `lame-cylinder*`, `kirsch-plate*`, `rotating-*`, NAFEMS LE1, LE2, LE3, LE5, LE6, LE7, LE10, `scordelis-lo-roof-*`, `pinched-cylinder`, `tie-patch`, `tube-torsion-coupling`, `pure-bending-coupling`, `cyclic-*`; `crates/solver/tests/{verification,plane,structural,one_d,couplings,inclined_symmetry,cyclic}.rs` |

## Synopsis

```json
[
  {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
  {"command": "model.load.create", "params": {"name": "push", "type": "pressure", "set": "top", "magnitude": 2}},
  {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"},
    "boundary_conditions": ["clamp"], "loads": ["push"]}},
  {"command": "solve.static", "params": {"step": "Load"}},
  {"command": "solve.probe", "params": {"step": "Load", "set": "top"}}
]
```

## Parameters

### `solve.static`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only static or coupled step | the step to solve; with several such steps and none named: "name the step: the model has … steps …" |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | cap on the model's unknowns; may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000, or more with memory | 400 000 000 | cap on the factor's entries (8 bytes each); may be raised for one solve ([Linear solvers](linear-solvers.md#memory-limits)) |
| `threads` | 1 to 256 | the session's (`FIELDCRAFT_THREADS` or the cores) | changes the time, never the result |

### The step

| Field | Value | Default | Meaning |
|---|---|---|---|
| `procedure` | `{"type": "static"}` | — | |
| `boundary_conditions` | names | none | active in this step; nothing carries over between steps |
| `loads` | names | none | active in this step |
| `output` | `displacement`, `reaction_force`, `stress`, `strain` | all | what the step requests |

### Boundary conditions and loads that act

| Definition | Form | Acts as |
|---|---|---|
| `fixed` | `target` | every degree of freedom of the target held at zero |
| `displacement` | `target`, `values` [u1, u2, u3, ur1, ur2, ur3] (`null` free) | prescribed values; rotations of solid nodes do not exist and are ignored |
| `symmetry` | `target`, `plane` `x`, `y`, `z` or `{"normal"}` | an axis plane holds global degrees of freedom; an inclined plane is the linear constraint n · u = 0 (and the rotations about its in-plane axes at nodes with rotations) |
| `force`, `moment` | `target`, `vector`, `distribution` `total` (default) or `per_node` | `total`: split by the faces' consistent nodal weights (area-weighted) over a set with faces, equally over a set of nodes; a reference point takes it whole. A moment needs rotations: shell or beam nodes, or a coupled reference point; in a 2D model a moment is `[0, 0, M]` on beam nodes |
| `traction` | `set`, `vector` | force per area on the set's faces, consistent nodal forces |
| `pressure` | `set`, `magnitude` | uniform, positive pushing in, consistent nodal forces on the faces (2D models: on element edges). A shell has two faces, one per side: a set of shells (geometry faces meshed with `mesh.shell`, surface bodies or element labels) names the loaded one with its `side` (`inside` or `outside` the volume the shells enclose, openings allowed; `towards` or `away_from` a point; `towards_axis` or `away_from_axis` an axis; `positive` or `negative` by the element's own normal), decided again after every remesh. On the `inside` or `outside`, `model.check` warns of each opening of the loaded surface (a loop of free edges) with the net force it leaves, p times its area (Stokes' theorem: Σ n dA over the faces is the loops' vector area) |
| `gravity` | `acceleration`, `set` (optional) | ρ a on the set's elements (or the whole model, point masses included) |
| `body_force` | `set`, `vector` | force per volume |
| `pipe_pressure` | `set`, `internal`, `external` | uniform pressures inside and around the set's pipes (beams with a pipe profile that has a bore): Lamé's wall stresses, and the axial force pair (1 − 2ν) A A_w per element of the closed-end force and the wall's Poisson strain ([Element library](elements.md#pipes-under-pressure)) |
| `centrifugal` | `angular_velocity`, `point`, `axis`, `set` (optional) | ρ ω² r away from the axis; solid and 2D elements only |
| `hydrostatic_pressure` | `set`, `density`, `level`, `gravity` and `up` (optional: from the model's gravity load) | p = ρ g max(0, h₀ − x·n̂) on the set's faces, n̂ the unit up direction and h₀ the free surface's height along it, positive pushing in; consistent nodal forces with the face rule, exact for this linear pressure on faces below the surface (a face the surface crosses is integrated through the kink at its Gauss points); 3D models only |
| `bearing_load` | `set`, `origin`, `axis`, `force` | a pressure on the half of the set's cylindrical faces the force points to (φ the angle about the axis from its direction, \|φ\| ≤ 90°), zero on the other half: p₀ cos φ on a set that covers that half symmetrically (a half cylinder, a whole bore, an arc centred on the force), else cos φ (a + b sin φ) with a and b chosen so the discrete nodal forces sum to the force exactly, with no transverse part. When that would need a negative pressure (an arc cut so asymmetrically that the faces cannot carry the force by compression) the load is refused. The force must be normal to the axis, and the faces' nodes within 1 / cos(π/12) − 1 = 3.53 % of their mean radius about it (the faceting of a circle of at least 12 segments per turn; a coarser one is refused with this limit in the message); 3D models only |
| `remote_load` | `set`, `point`, `force`, `moment` (each default 0) | a force and moment at a remote point carried to the set's faces (area weights) or nodes (equal weights) as a distributing coupling spreads them: nodal forces whose total force and total moment about the point are the given ones, exactly; a moment is taken by every set whose nodes span a plane or a volume, by a set on one line (the spread s₂ + s₃ across it at most 1e-8 of the along-line spread s₁, from the eigenvalues of Σ w r rᵀ) only about axes normal to the line, and by a single point not at all (the same test a distributing coupling takes for its rotations, which it accepts on a set that spans a plane or a volume and refuses on a line or a point, so the coupling and the load accept the same sets); 3D models only |
| `temperature` | `target`, `value` | thermal strain α (T − T_ref) of the target's nodes ([Heat transfer](heat-transfer.md)) |
| `temperature_field` | `target`, `expression`, `length_unit`, `temperature_unit` | the same with a temperature that varies over the part: an expression of each node's x, y, z, such as `sqrt(x^2 + y^2) + z` (`+ - * / ^`, parentheses, `pi`, `sqrt abs exp ln log10 sin cos tan asin acos atan atan2 min max pow`, radians), written in the units it names (left out, the input units'); a value below absolute zero or not finite at a node is refused (NAFEMS LE11) |

In a 2D model loads lie in the XY plane: surface loads act on element edges, forces are totals
over the thickness (or the circumference, axisymmetric), and a vector with a Z component is an
error. Heat loads (`surface_flux`, `convection`, `heat_source`) have no effect in a static step.

### Initial fields

A model can carry named initial fields: a temperature or a stress (xx, yy, zz, xy, xz, yz) per
node label, usually mapped from another analysis (a moulding, casting or thermal simulation, or
another mesh of the part) to solve the warpage and stress after ejection. Static and coupled
temperature–displacement steps start from them; other procedures leave them out with a warning.

- An initial **temperature** T₀ is where thermal strain is measured from, ε_th = α (T − T₀)
  (nodes without one start at the material's reference temperature), so a part cooled to a
  uniform temperature warps by its own temperature field.
- An initial **stress** σ₀ adds to the stress, σ = D (ε − ε_th) + σ₀, and loads the solid elements
  with −∫ Bᵀ σ₀ dV (`Solid::initial_stress_load`): whatever part of it the supports do not hold is
  released into deformation; a self-equilibrated σ₀ held by the supports moves nothing.

`model.initial_field.map` fills a field from a solved step (a heat transfer step's frame or a
coupled step's temperatures, a static step's stresses) of this model or of another `.fc`
file on another mesh. `fieldcraft_fem::transfer::Locator` finds the source's solid element
holding each target node by a bucket grid and Newton's method on the isoparametric map, and
interpolates by that element's shape functions (consistent interpolation; de Boer, van Zuijlen &
Bijl 2007), which reproduces uniform and linear fields exactly on any two meshes. A node outside
the source by at most the tolerance (a quarter of the source's mean element size by default)
takes the value at the closest point; nodes farther out get none and are counted in the reply.
`model.initial_field.delete` removes a field.

## Loads from a solved flow

`model.load.from_fluid` puts the pressure and wall shear of a solved finite-volume fluid step on the
faces of solids or shells, for parts that bend too little for the flow to notice:

```json
{"command": "model.load.from_fluid", "params": {"name": "Wind", "step": "Flow", "file": "duct.fc",
  "walls": ["cover"], "set": "cover_outside", "tolerance": 0.5, "max_lost": 0.05}}
```

The two meshes need not match. Every wall face is sampled at points, each paired with the closest
point of the structure's faces, and its force goes to that face's nodes by their shape functions
(Farhat, Lesoinne & Le Tallec 1998), so the nodal forces do the work of the wall's traction and add
up to its force. The moment is the same too, but for the gap between the surfaces times the force.
The reply gives force, moment and area of both sides; the structure's area is that of the wall that
reached it, not of the set. Wall force farther from the set than
`tolerance` reaches nothing; when that is more than the fraction `max_lost` of all of it, the
command refuses, and `walls` names the wall groups the set lies on.

`frame` picks a kept frame (the last by default), `from` the mean of the frames from a time on;
`dry_pressure` is the gauge pressure behind the wall. The shear is as accurate as the flow's mesh at
the wall. The load is stored as nodal forces with the places of their nodes: after solving the flow or meshing the
structure again, run the command again under the same name. The model check refuses the load when one
of its nodes is gone or has moved, but not when only the faces between them changed.

## Theory

The principle of virtual work with the isoparametric elements of the [Element
library](elements.md) gives K u = f, K = Σₑ ∫ Bᵀ D B dV assembled over the elements, f the
consistent loads (∫ Nᵀ t dA for tractions and pressures, ∫ Nᵀ b dV for body forces and gravity,
∫ Bᵀ D ε_th dV for thermal strain).

**Constraints.** Every degree of freedom is free, prescribed (a boundary condition), dependent
(a coupling, tie or inclined symmetry plane), or inactive (a reference point direction no
coupling ties). The constraint rows are eliminated one at a time in a fixed order (boundary
conditions, then couplings by name, nodes by label), each dependent unknown chosen as the row's
intended one or else the largest coefficient (Abel & Shephard 1979), until every unknown is a
combination of the free ones q and the prescribed values u_p:

```text
u = T_f q + T_p u_p
(T_fᵀ K T_f) q = T_fᵀ (f − K T_p u_p)
r = T_pᵀ (K u − f)
```

No penalty numbers and no Lagrange multipliers enter, so the reduced matrix stays symmetric
positive definite; without couplings T_f is the identity on the free unknowns. A redundant row is
dropped when the prescribed values satisfy it and refused as contradictory otherwise. The
coupling, tie and spring formulations are in [Constraints and
connectors](constraints-and-connectors.md).

**Stress recovery.** Each element evaluates σ = D (ε − ε_th) at its integration points and
extrapolates to its nodes with its linear corner functions fitted by least squares (mid-side
nodes take the mean of their edge's corners; Hinton & Campbell 1974). The nodal stress is the
plain average over the elements sharing the node; a shell contributes its top surface (the side
its normal points to). The von Mises stress is that of the averaged tensor. Where two materials or
thicknesses meet the stress jumps and the average belongs to neither side: the solve warns when an
element there has over 5 % more than the largest nodal stress.

![The linear static pipeline](../../media/manual/linear-static-1.svg)

### Cyclic symmetry

A model with a cyclic symmetry (`model.cyclic_symmetry.create`) is one sector of a part of N equal
ones, solved as the whole part. A load that repeats in every sector moves every sector alike
(Thomas 1979, harmonic index k = 0), so with R the rotation through 2π/N about the axis the paired
nodes of the two cuts are tied by u_high = R u_low and θ_high = R θ_low, eliminated like the other
constraints. A node on the axis belongs to both cuts and moves along the axis only.

- **Loads** are those of one sector and repeat in the others. Pressure, a centrifugal load about the
  same axis and vectors along the axis are taken everywhere; a remote load only counts as one when
  its point is on the axis too. A force, traction, body force, moment, bearing or remote load that
  leans off the axis (or a remote load whose point is off it) turns with its sector (the force on
  each blade); on a set that reaches both cuts at one pair it is refused, and so are gravity and a
  hydrostatic pressure that lean off the axis.
- **Boundary conditions** at both nodes of a pair hold every direction, the one along the axis, or
  use a cylindrical support about the axis; one global direction across it is refused. The
  directions a cylindrical or frictionless support holds at the two nodes may differ by 2·10⁻⁴ rad
  at most, even where the pairing tolerance is wider: a support on cuts further off is refused, so
  align their nodes more closely. At a node on the axis, hold every direction or the one along the
  axis; directions across the axis are held there anyway, and one that leans off it is refused.
  The sector still needs holding along the axis and against turning about it.
- **Results.** At the cuts the stresses are averaged over the elements of both, and the reaction of
  a pair is given at the low node alone, so N times the sector's axial reaction is the part's.
  A node on the axis belongs to all N sectors: its reaction is the sector's share, 1/N of the part's.
  Across the axis a sector's loads and reactions do not balance: its neighbours push on the cuts.
- **Not taken yet:** reference points, couplings, ties, bonds, point masses, springs, connectors,
  contact, orthotropic materials, axisymmetric and generalized plane strain sections, coupled
  temperature–displacement steps. Every other analysis, the grid solver and the decks refuse a
  model that holds a cyclic symmetry.

## Factor of safety

For a solved static mesh, the dimensionless yield safety factor is the explicitly supplied
material yield strength divided by the recovered nodal von Mises stress. At a node shared by
different materials, the smallest incident yield strength is used with that averaged stress.
A zero stress gives an infinite factor. The report includes the minimum factor and node label;
an infinite maximum is reported as "infinity" and drawn above the finite legend range. A path
plot (`results.path`) interpolates the six nodal stress components at each station and divides
the containing element's yield strength by the von Mises stress of that tensor, so it can differ
from the yield strength over an interpolated von Mises plot, and from the contour at a node
shared by different materials.

```json
{"command": "results.contour", "params": {"step": "Load", "field": "safety_factor", "range": {"max": 10}}}
```

Assign yield strengths using `model.material.strength` before solving; missing strengths are
reported by material name. Stale results must be solved again. Nonlinear static frames retaining
stress use the initial specified yield strength, not the current hardening stress. A linear
static deformation animation keeps the safety factor of the solved load unchanged. This is a
von Mises yield check for ductile materials, not a failure, fatigue, buckling, or ultimate-load
prediction. The factor reflects nodal stress averaging and is sensitive to mesh and stress
recovery; it is not a design certification.

## Difference of two results

`results.difference` subtracts a nodal field of one solved step from the same field of another on
the same mesh, node by node: two load cases, or two stored frames of one step. It replies the
smallest and the largest difference with their nodes and the field's value in each result, and the
same for each node of `nodes` or `set`. A difference that is no finite number, as of the infinite
safety factors of a node without stress, is `null` in the list and left out of the extremes; `min`
and `max` are `null` when no node has one.

```json
{"command": "results.difference", "params": {"step": "Hot", "minus": "Cold", "field": "von_mises", "set": "fillet"}}
```

The field is computed in each result and then subtracted. A displacement component or a stress
component is linear, so between two linear steps with the same stiffness, supports and prescribed
values its difference is the response to the difference of the loads with those prescribed values
set to zero. A magnitude is not linear, nor is a von Mises stress: the difference of two
`displacement` magnitudes is not the magnitude of the difference. Mode shapes, whose size is
arbitrary, are refused.

## Algorithm

1. **Select and check.** The step named, or the only static or coupled step. A model with
   contact is refused: "contact (`name`) in linear static steps: a model's contacts apply to all
   its steps, so solve its nonlinear static or explicit dynamic steps, or remove the contacts to
   solve this one".
2. **Mesh** (`system::Mesh::new`): sections to elements with their D and formulation, trusses,
   shells, beams, point masses, springs; refused section kinds and formulations are named. More
   than `max_dofs` unknowns: "the model has N degrees of freedom; the limit is M".
3. **Temperatures.** A coupled step solves its steady heat conduction first; a static step takes
   its temperature loads (nodes they do not reach stay at their material's reference
   temperature).
4. **Pattern and order.** The node graph of all elements; the nested dissection order of its
   nodes ([Linear solvers](linear-solvers.md)); reference point equations follow the mesh nodes.
5. **Reduction.** Symmetry, coupling and tie rows and the prescribed values build the
   transformation; its memory is checked against the factor budget before it is allocated. Every
   unknown prescribed: "every degree of freedom is prescribed; there is nothing to solve".
6. **Loads and assembly.** f from the step's loads (and the thermal loads); K assembled in
   rounds of 4096 elements in parallel, added in label order.
7. **Factor and solve.** K_ff = T_fᵀ K T_f is factored by Cholesky against
   `max_factor_entries`; a pivot at or below 10⁻¹⁰ of its diagonal is reported as
   "the stiffness is singular at node N in direction: the model can move without straining
   (missing or insufficient boundary conditions, a part not connected to the rest, or a reference
   point direction nothing holds)". A non-finite solution is refused as ill-conditioned.
8. **Recover.** Reactions, element stresses (in parallel, collected in label order), shell
   section forces and stresses, beam end forces with their body-force loads, nodal averages.
9. **Balance.** The applied and reaction totals per direction (the forces of springs to the ground
   included); a difference above 10⁻⁶ of the largest load or reaction is a warning naming it.

Every step is bounded: the work is fixed by the model size, and the only caps are `max_dofs` and
`max_factor_entries`.

## Output

The reply (in the display units):

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations`, `factor_entries` | the step, its unknowns, the free ones solved for, the factor's entries |
| `max_displacement` | `{node, value}`: the largest displacement magnitude |
| `max_von_mises` | `{node, value}`: the largest nodal von Mises stress; null in a model of beams alone, whose stress is not at their nodes: see `max_beam_von_mises`. Beside other elements a warning says that the beams are not in it |
| `max_beam_von_mises` | `{element, value}`: the largest von Mises stress in the beams' sections ([below](#stress-in-beam-sections)), of the beams that have one: null without beams, and when all are of a `general` profile, pipes under pressure or I sections with a web wider than half their flanges. The `warnings` of `results.beam.stress` count those left out |
| `applied_total`, `reaction_total` | force sums along X, Y, Z (moments excluded); a component below 10⁻⁹ of the sum of the terms' magnitudes is set to 0 |
| `reference_points` | per coupled reference point: `name`, `label`, `displacement` (3 translations, 3 rotations), `reaction` (forces, moments) |
| `max_temperature` | coupled steps: `{node, value}` |
| `warnings` | what was ignored or left out (dashpots, plasticity, shells under temperature, balance) |

A linear static step's stress can be cycled for its fatigue life: [Fatigue (stress-life)](fatigue.md).

The stored result has per node (label order) the displacement, rotation (zero at solid and truss
nodes), reaction, reaction moment, averaged stress (xx, yy, zz, xy, xz, yz) and von Mises stress;
per element the integration-point and nodal stresses; per shell section forces and surface
stresses; per beam end forces. `solve.probe` reads them at nodes (`nodes`, `set` or the nearest
nodes to points `at`) with the principal stresses, and with `elements` per element.
`results.contour` draws `displacement`, `displacement_x/y/z`, `von_mises`,
`max/mid/min_principal` and `stress_xx` … `stress_yz`; `results.reactions` sums reaction forces
and moments over sets about a point, with the moments held rotations carry, and lists the supports held at
a reference point, which are in the total; `results.export.vtu` writes displacement, rotation, reaction,
stress and von Mises for ParaView.

### The deformed shape of beams

The deformed shape draws a two-node beam as the solution bends it, not as a straight line between
its moved nodes: the element's own interpolation, which is exact between loaded nodes, plus the
deflection of the clamped element under its uniform load (gravity, a body force). A beam of one
element on two simple supports therefore shows its midspan sag, 5 q L⁴/(384 E I), and one clamped at both
ends q L⁴/(384 E I); with the Timoshenko theory q L²/(8 G A_s) more. The sections turn with the nodes, so members that meet at
a rigid joint keep their angle; with shear flexible beams the axes leave a joint at slightly
different angles, by the shear strain. Three-node beams follow their quadratic shape functions.
Mode, buckling and harmonic shapes are drawn the same way, without the load's part. The automatic
scale counts the sag between nodes too; the contours still read the nodes. Explicit steps, whose rotations can be large, draw
straight beams.

### Beam forces along a member

`results.beam.diagram` gives the axial force N, the shears V_y and V_z, the torque T and the
bending moments M_y and M_z along beams (`path` writes them as a CSV table).

- **Members.** Beam elements join into a member where exactly two of the chosen ones (`elements`,
  `set`, or every beam) meet at a node. A set of a column alone runs through the joints with its
  girders. A member runs in the direction of its lowest-labelled element, whichever way the others
  are numbered.
- **Signs.** The values are the force and moment on the cut whose outward normal points along the
  member (x), in the section's axes: y the profile's width direction, z = x × y its height
  direction. N is positive in tension, and σ = N/A + M_y z/I_y − M_z y/I_z: a positive M_y pulls
  on the +z side, a positive M_z on the −y side. With z up, a sagging beam has a negative M_y.
  Along a straight member with one direction of its axes dM_y/dx = V_z and dM_z/dx = −V_y.
- **Between nodes.** A two-node beam carries only a uniform load between its nodes (gravity, a
  body force), so equilibrium gives the curve from the two end values exactly: straight lines for
  the forces, parabolas for the bending moments (Timoshenko 1955, ch. III). The table has
  `stations` points per element and one more where a bending moment peaks between them. A point
  load at a node inside a member shows as two values at the same `s`, one of each element. Three-node beams
  give their end values only, so a load at their middle node shows at their ends.
- **Corners and bends.** Where the section's axes turn along a member (`axes_turn`), the values
  are in the axes of the cut at that point; a curved three-node beam has other axes at each end. The reply
  gives the axes of the cut at the member's start (`axes`). Where two-node beams stand for a curve, the cuts
  turn along each element to stay square to it: its force there is the same, but read in turned axes its
  components are no longer straight lines and parabolas.

`results.beam.show` draws them in place of a contour: `diagram` the curve along each member,
`members` the members in the legend's colours (grey otherwise), `labels` each member's largest and
smallest value. The legend states the sign convention.

- Bending moments are drawn on the side they pull on, whatever their sign. The other quantities
  are drawn towards the section's +z axis (V_y: +y) where they are positive.
- The largest value is drawn a tenth of the model's size high; `size` changes that share.
- Under a diagram the members are drawn as their axes, where the curves start, so that their
  sections do not hide small values. A saved view keeps the diagrams.
- The legend always includes 0, and its bands are cut exactly where the curve crosses them.
- In the window the largest values are labelled first, each beside its point. Those with no room
  are left out: zoom in to see them.

The values are checked against statics: a cantilever with forces and a twist at its tip, simply
supported and clamped beams under a line load (q L²/8, q L²/12 and q L²/24), a point load, two
beams joined by a hinge, a joint of three beams and a quarter circle of three-node beams (tests in
`crates/engine/src/cmd/beam_diagram.rs`). The drawn peaks are checked against the table in
`crates/engine/src/beam_plot.rs`.

### Stress in beam sections

After a static solve of beams alone the first picture is von Mises' stress on their sections: every
point of the drawn profile in the colour of its own stress. `results.contour` with `von_mises` shows
it again. In a model that also has shells or solids, the beams' sections and the other elements share
one legend. `results.beam.show` chooses the quantity: `von_mises`, `stress` (the normal stress alone)
or `utilisation` (von Mises over the yield strength, 1 at yield).

`results.beam.stress` gives the numbers for each member and for all: the largest von Mises stress,
the most tensile and the most compressive normal stress, and the least safety factor, each with the
element, the distance along the member and the point of the section. `path` writes them as a CSV
table. `solve.static` replies the largest von Mises stress as `max_beam_von_mises`.

The stress comes from all six section forces:

- **Normal stress** of the axial force and both bending moments, σ = N/A + M_y z/I_y − M_z y/I_z.
- **Shear stress** of both shear forces and the torque:

| Profile | Shear force | Torque |
|---|---|---|
| Rectangle | exact for the material's Poisson's ratio (Timoshenko, Goodier) | Saint-Venant's series |
| Circle, pipe | exact for the material's Poisson's ratio (Love) | T r/J |
| I | shear flow V Q/(I t) through flanges and web | T t/J at the walls' faces, with the joint's thickness where web and flange meet |
| Box | shear flow V Q/(I t) round the closed wall | Bredt's T/(2 A_m t) and the walls' own twist, largest at the outer face |
| Outline of any shape | Saint-Venant's flexure for the material's Poisson's ratio, solved on a mesh of the outline | Saint-Venant's torsion on the same mesh, about the shear centre |

- **Von Mises** √(σ² + 3 τ²) at each point.

**What is not in it.** The normal stress of restrained warping, which matters where an open section
such as an I is twisted and held at its end; buckling; and what a joint, a hole or a concentrated
load raises near itself. Replies and the legend say so.

- **Sections.** A `general` profile has properties and no outline, so it has no stress; its beams are
  counted in `warnings` and drawn grey.
- **An I with a thick web**, wider than half its flanges, has a normal stress and no von Mises stress or safety
  factor: it behaves as a solid bar, and the shear flow of thin walls would read too low. Not supported yet;
  counted in `warnings`.
- **An outline** (`model.section.outline.create`) is solved the first time its stress is asked for, on triangles of the
  size it was made with, or larger ones where that would take more than about 20 000. Its normal stress counts the product of
  inertia, so an angle's is largest where its own bending axis puts it. At a sharp inner corner the elastic shear
  stress has no limit, and a number read there would only tell the mesh's size: within 0.4 of the thinner wall
  (or of the corner's shorter side, or of the way to a nearer hole) the shear at the zone's edge is taken instead. `warnings` and the legend give that distance for each section, and say
  when the zones cover more than a tenth of its area. Draw the fillet as it is made to have its stress (`crate::section_field`).
- **Along the member** the normal stress' peaks between the nodes of two-node beams are found exactly,
  and von Mises is looked at there, at the ends and between. Over the section it is looked for at
  points along the walls' faces and all over a solid section, which can miss a peak between them by about 0.5 %.
  Three-node beams are looked at at their ends.
- **A rectangle wider than it is deep** along the shear force has more at the middle of its sides than the
  3 V/2 A of the mean: 1.15 times that for a square, 2.1 times for a strip four times as wide as deep (ν = 0.3).
- **The torsion stress of an I** takes its J with the strips' free ends and joints counted (SCI P385,
  app. B.2). The beam's stiffness takes the sum of b t³/3, which is 2 to 10 % higher.
- **Safety factor.** The yield strength (`model.material.strength`) over the von Mises stress. Beams
  of a material without a yield strength have none. Pipes under pressure have neither, as their hoop
  stress is not part of this stress.
- The nodes of beams have no stress of their own: it differs over the section, and a node has one
  value. `max_von_mises` and, beside other elements, the contour of the safety factor are of those others.
  In a model of beams alone `results.contour` with `safety_factor` shows the utilisation on their sections,
  its inverse.
- **After an edit** the stress is withheld until the step is solved again: it is of the sections and the
  materials of the solve. The section forces stay, as the displacements do.

**One cut.** `results.beam.section` (Evaluate › Inspect Beam, or right-click a beam of the result)
cuts the member an `element` is in at the distance `s` from its start, at its largest von Mises
stress when `s` is left out, and gives the six section forces there, the largest stresses with their
points, the safety factor and the stress over the whole section, inside and out, as a mesh of
triangles. The window draws it to scale: a slider moves the cut along the member, *Go to the largest*
returns to the worst one, the pointer reads the stress at any point, and a frame in the view shows
where the cut is. The colours of von Mises and the utilisation run to the member's largest value, so
they mean the same at every cut. Where a load acts on a node inside the member the forces differ on
its two sides, and `side` says which is meant. The signs are those of `results.beam.diagram`; what is
not in the stress is the same as above.

The shear stresses are checked to add up to their forces, to cross no free surface, and against
textbook peaks; for rectangles, boxes and I sections, slender and stocky, the largest one of each
force is at most 3 % below a numerical solution of the section, away from its re-entrant corners, and the
largest von Mises stress of all six together at most 3 % in ordinary sections and 8 % in an I whose web is 0.3 to 0.5 of
its flanges' width (36 such sections, 100 high, 30 to 300 wide, flanges of 3 to 35, ν = 0.3). The
normal stress is checked against each section's hand formula and a solid model of the same bar (tests in
`crates/fem/src/beam_stress.rs` and `crates/engine/src/cmd/beam_stress.rs`), and the cuts against the tables of the
other two commands (`crates/engine/src/cmd/beam_section.rs`). Outlines are checked against a separate numerical solution:
with all six forces together on an angle, a channel and a C with unequal flanges, the largest von Mises
stress is at most 2 % below it. Outlines of a rectangle, an I and a box are checked against their
formulas (`crates/solver/src/section/tests.rs`).

## Worked example

The `bracket-hex` sample: the filleted steel L-bracket meshed all-hex in 30 mapped blocks,
clamped at the end of its upright and loaded with 1 kN at the end of its foot. It shows a linear
static solve with its reply, a probe at the loaded end, the stress peak and the balance of loads
and reactions.

| | |
|---|---|
| **Geometry** | `tests/corpus/filleted-bracket-blocks`: 8 mm thick L-bracket, foot 60 mm along x, upright 50 mm along y, 40 mm along z, R6 fillet, an 8 mm hole through each leg; 30 cells |
| **Mesh** | `mesh.hex.blocks`, hex20 of 3 mm: 5 778 elements, 27 708 nodes, all valid, scaled Jacobian min 0.705, mean 0.940 (`mesh.quality`) |
| **Material** | steel: E = 210 GPa, ν = 0.3, ρ = 7 850 kg/m³ |
| **Boundary conditions** | `Clamp`: set `top` (the upright's end face in every cell that has it) fixed |
| **Load** | `Push`: force [0, −1000, 0] N, total, on set `tip` (the foot's end face) |
| **Step** | `Load`, static |
| **Units** | mm, t, s, N, MPa |

```json
[
  {"command": "file.sample", "params": {"name": "bracket-hex"}},
  {"command": "solve.static", "params": {"step": "Load"}},
  {"command": "solve.probe", "params": {"step": "Load", "at": [[60, 4, 20]]}},
  {"command": "solve.probe", "params": {"step": "Load", "nodes": [428]}},
  {"command": "results.reactions", "params": {"step": "Load"}},
  {"command": "results.deformed", "params": {"step": "Load", "show": true, "scale": "auto"}},
  {"command": "results.contour", "params": {"step": "Load", "field": "von_mises"}}
]
```

Results from the `solve.static` reply, `solve.probe` and `results.reactions`. The solve took
6.1 to 11.3 s wall time on 14 threads in separate runs (Apple M4 Max, CPU, with other jobs
running on the machine). The reference deflection is the 48 016-element tet10 solution of the
unpartitioned part held by `the_hex_bracket_bends_like_the_fine_tet_solution`
(`crates/engine/src/sample.rs`, from `crates/testkit/tests/bracket_blocks.rs`).

| Quantity | FieldCraft | Reference | Difference |
|---|---|---|---|
| `dofs`, `equations` | 83 124, 82 065 | | |
| `factor_entries` | 91 826 205 | | |
| u_y at the foot's end, node 27196 at (60, 4, 20) | −0.5086 mm (u_x −0.1698 mm) | −0.5093 mm | −0.13 % |
| `max_displacement` | 0.5511 mm, node 27053 | | |
| `max_von_mises` | 295.10 MPa, node 428 (σ_yy 290.7 MPa, σ₁ 296.1 MPa) | | |
| `applied_total` y | −999.999999999999 N | | |
| `reaction_total` y | 999.999999981553 N | 1 000 N | 1.8 × 10⁻¹¹ |
| Reaction moment about the origin, set `top` | (−20 000.0, 0.0, 60 000.0) N·mm | −(r × F) of the load at x = 60, z = 20: (−20 000, 0, 60 000) N·mm | < 10⁻¹⁰ |

![Von Mises stress on the deformed hex20 bracket, the clamp on the upright's end and the load on the foot's end, peaking at the upright's hole](../../media/manual/examples/structural-linear-static.svg)

**What to look at.** The deformed shape (scale 15.9) bends both legs about the fillet. The stress
runs round the fillet and peaks at the edge of the upright's hole, 295 MPa, where the hole
interrupts the upright's bending stress; the peak is a nodal average of the elements' stresses
extrapolated from their integration points. The reactions at the clamp carry the whole 1 kN and
its moment about the origin to rounding, the balance check of step 9 of the algorithm, and the
probe at the foot's end lies within 0.13 % of the fine tet10 solution.

## Verification

| Case | Reference | Error | Tolerance | Test |
|---|---|---|---|---|
| Patch test, every solid and 2D element | theory | < 10⁻¹² (3D), < 10⁻¹⁵ (2D) | exact | `patch-*`, `patch_test_every_element`, `patch_test_every_element_and_theory` |
| Uniaxial tension by pressure, distorted block, every solid | theory | σxx = p, balance to 10⁻⁹ | exact | `uniaxial_tension_by_pressure` |
| Gravity and body force totals | theory: ρ g V | 10⁻⁹ | exact | `gravity_and_body_force_totals` |
| Cantilever, Timoshenko deflection | theory | hex20 0.013 %, hex8 incompatible 0.16 %, tet10 0.018 %; reactions < 10⁻⁴ % | 0.5 % | `cantilever-hex20`, `cantilever-hex8-incompatible`, `cantilever-tet10` |
| Cantilever convergence: hex8, tet4, wedge6 | theory | monotone, rate > 1.5; < 4 %, 12 %, 4 % at 40 × 8 × 8 | as stated | `cantilever_tip_deflection_and_convergence` (heavy) |
| Lamé thick cylinder, plane strain (3D quarter, 2D plane strain, axisymmetric) | theory | u_r ≤ 0.00042 %, σ_θ −0.18 % to −0.41 %, σ_z +0.42 % | 0.1 %, 1 % | `lame-cylinder`, `lame-cylinder-plane-strain`, `lame-cylinder-axisymmetric` |
| Lamé thick cylinder with closed ends, generalized plane strain (end caps' force on the reference point) | theory | u_r −0.00027 %, σ_z +0.25 %, w < 10⁻⁴ % | 0.1 %, 1 % | `lame-cylinder-generalized-plane-strain` |
| Kirsch plate, K_t = 3 at the hole | theory | +0.40 % (3D), +0.096 % (plane stress) | 2 % | `kirsch-plate`, `kirsch-plate-plane-stress` |
| Rotating disc (plane stress) and cylinder (axisymmetric) | theory | ≤ 0.2 % | 1 % | `rotating-disc-plane-stress`, `rotating-cylinder-axisymmetric` |
| Cyclic symmetry: rotating disc and twisted annulus, one sector of twelve | theory | displacements ≤ 0.0002 %, σ_θ −0.11 % and +0.23 %, τ_rθ −0.39 % | 0.1 %, 1 % | `cyclic-rotating-disc`, `cyclic-annulus-twist` |
| Cyclic symmetry: a skewed sector about a leaning axis against the whole part (hex8, hex20, tet4, wedge6, shells; 2 to 8 sectors) | theory (invariance) | displacements, stresses and reactions < 10⁻⁸ | 10⁻⁸ rel. | `crates/solver/tests/cyclic.rs` |
| NAFEMS LE1 elliptic membrane | benchmark | +0.18 % (hex20 layer), −0.056 % (plane stress) | 1 % | `nafems-le1`, `nafems-le1-plane-stress` |
| NAFEMS LE10 thick plate | benchmark | +0.86 % | 2 % | `nafems-le10` |
| NAFEMS LE5 Z-section cantilever | benchmark | −1.35 % | 2 % | `nafems-le5` |
| NAFEMS LE7 axisymmetric cylinder/sphere | benchmark | axisymmetric shell −0.22 % against the thin-shell target; axisymmetric solid +0.05 % against the converged solid (−2.23 % against the thin-shell target, a different model) | 1 % | `nafems-le7-axisymmetric-shell`, `nafems-le7` |
| NAFEMS LE2, LE3, LE6; Scordelis–Lo; pinched cylinder (shells) | benchmark | see [Element library](elements.md#verification) | | |
| Scordelis–Lo roof with solids | benchmark | 0.33 % | 2 % | `scordelis-lo-roof-solid` |
| Tie patch test, non-matching meshes | theory | < 10⁻⁴ % | 10⁻⁹ rel. | `tie-patch` |
| Tube torsion through a kinematic coupling | theory | rotation 0.0006 %, shear stress 0.29 % | 0.5 %, 1 % | `tube-torsion-coupling` |
| Pure bending through a distributing coupling | theory | stress < 10⁻⁴ %; rotation < 10⁻⁴ % (the coupling is the L2 fit over the end face's element faces, Zienkiewicz, Taylor & Zhu 2013, §6.6) | 0.5 %, 1 % | `pure-bending-coupling` |
| Uniform tension through a distributing coupling on the end face | theory | displacement and stress < 10⁻⁴ % | 10⁻⁸ rel. | `tension-coupling` |
| Inclined symmetry plane against the axis-aligned image and the whole part | theory (frame indifference) | displacements < 10⁻⁹, stresses < 10⁻⁸; balance < 10⁻⁸ | as stated | `crates/solver/tests/inclined_symmetry.rs` |
| Filleted bracket, peak fillet stress (mesh-converged reference) | theory (convergence study) | within 3 % (fine), 5 % (coarse); reaction exact | 3 %, 5 % | `filleted-bracket-fillet-stress`, `-coarse` |
| A buckling preload equals the static solution, 1 and 3 threads | determinism | bit for bit | exact | `buckling_preloads_match_static_with_loads_motion_and_temperature` |
| Field transfer of uniform and linear fields, tet4, tet10, wedge6, pyramid5, hex8, hex20 | theory | < 10⁻¹² | exact | `crates/fem/src/transfer.rs` tests |
| Initial stress held by the supports; linear residual stress and linear initial temperature released in a free beam (w″ = 2 s / (E H), w″ = α g) | theory (Timoshenko & Goodier §150) | < 10⁻⁸ | 10⁻⁸ | `crates/solver/tests/initial.rs`, `initial-temperature-beam`, `initial-stress-beam` |
| Linear temperature and uniform stress mapped from hex20 onto tet10 of other divisions, then held | theory | 10⁻⁹ K, 10⁻⁷ rel.; solved stress 10⁻⁶ rel. | as stated | `cmd::initial::tests` |
| Errors and caps | singular model names a node; `max_dofs`, `max_factor_entries` refuse with the byte estimate | — | — | `errors_name_the_problem` |

## Limitations

- Small displacements and linear elasticity: plasticity, damage and erosion are left out with a
  warning; hyperelastic materials take their small-strain linear limit. For large deformation,
  plasticity or contact use [Nonlinear static](nonlinear-static.md).
- Contact is refused; ties are linear constraints.
- Shells and beams take no thermal strain (a warning says so); centrifugal loads on trusses,
  shells, beams and point masses are refused.
- Dashpots are ignored with a warning.
- A rotation boundary condition on a solid node has no effect (solid nodes have no rotations).
- Couplings and shells are refused in 2D models.
- Initial fields: mapped from static, heat transfer and coupled steps only, onto and from solid
  elements only (an initial stress in 2D or hybrid elements is refused, shells, beams and
  trusses leave it out with a warning); they are keyed by node label, so a remeshed part needs
  them mapped again. The deck writers refuse them by name.
- tet10 integrates the initial-stress load −∫ Bᵀ σ₀ dV only approximately once σ₀ varies
  more than linearly across an element: its four-point rule is exact to degree 2, and the
  integrand is cubic for a quadratic σ₀. A self-equilibrated σ₀ then gives a spurious load. In
  `crates/solver/tests/initial.rs`, σ_xx = s (1 − 12 ζ²) through a beam held at its ends (the
  exact solution moves nothing) moves a tet10 mesh of 8 × 2 × 2 cells by 3·10⁻³ of s L / E and
  changes the stress by 0.7 % of s (the reactions still balance), where hex8 and hex20, whose
  product rules integrate this load exactly on undistorted elements, give zero to rounding.
  The error falls with the mesh size (16 × 4 × 4 cells: 2.3·10⁻⁴ and 0.18 %); where a residual
  stress varies sharply, use hex20 or a finer tet10 mesh.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/solve.rs` | `STATIC` spec, `run_static`, `limits`, `FACTOR_ENTRY_CEILING`, `factor_ceiling`, `solve.probe` |
| `crates/solver/src/analysis.rs` | `solve_static`, `static_on`, `assemble`, `pattern`, `reduction`, `factor_error`, `StaticResult` |
| `crates/solver/src/system.rs` | `Mesh::new`, `loads`, `prescribed`, `temperature_loads`, `add_thermal_loads`, `inelastic_warnings`, `BALANCE_TOLERANCE` |
| `crates/solver/src/constraints.rs` | `Reduction`, `coupling_rows`, `symmetry_rows` |
| `crates/solver/src/cyclic.rs` | a sector's cut ties, axis nodes, refusals, stresses and reactions at the cuts |
| `crates/solver/src/tie.rs`, `discrete.rs` | tie rows; point masses, springs |
| `crates/solver/src/sparse.rs`, `ordering.rs`, `cholesky.rs` | assembly, ordering, factorization ([Linear solvers](linear-solvers.md)) |
| `crates/fem/src/element.rs`, `face.rs` | element kernels, stress extrapolation, pressure loads |

## References

- O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu. *The Finite Element Method: Its Basis and Fundamentals*, 7th ed. Butterworth-Heinemann, 2013.
- T. J. R. Hughes. *The Finite Element Method.* Dover, 2000.
- R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt. *Concepts and Applications of Finite Element Analysis*, 4th ed. Wiley, 2002.
- J. F. Abel, M. S. Shephard. *An algorithm for multipoint constraints in finite element analysis.* IJNME 14(3):464–467, 1979.
- E. Hinton, J. S. Campbell. *Local and global smoothing of discontinuous finite element functions using a least squares method.* IJNME 8(3):461–480, 1974.
- A. George. *Nested dissection of a regular finite element mesh.* SIAM J. Numer. Anal. 10(2):345–363, 1973.
- E. Ng, B. W. Peyton. *Block sparse Cholesky algorithms on advanced uniprocessor computers.* SIAM J. Sci. Comput. 14(5):1034–1056, 1993.
- NAFEMS. *The Standard NAFEMS Benchmarks*, TNSB Rev. 3, October 1990.
- R. H. MacNeal, R. L. Harder. *A proposed standard set of problems to test finite element accuracy.* Finite Elements in Analysis and Design 1(1):3–20, 1985.
- S. P. Timoshenko. *Strength of Materials, Part I: Elementary Theory and Problems*, 3rd ed. Van Nostrand, 1955.
- S. P. Timoshenko, J. N. Goodier. *Theory of Elasticity*, 3rd ed. McGraw-Hill, 1970.
- D. L. Thomas. *Dynamics of rotationally periodic structures.* IJNME 14(1):81–102, 1979.
