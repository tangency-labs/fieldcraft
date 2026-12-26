# Supports: frictionless, cylindrical, one-sided and remote displacement

Four supports for assembly studies hold a part where it rests on, turns in or is driven by
something left out of the model. A **frictionless support** holds the motion normal to a set's
faces, flat or curved, and leaves the motion along them free. A **cylindrical support** holds any of
the radial, axial and tangential motions of a set's nodes about an axis, each at zero or at a value
of its own. A **one-sided support** stops a set in one direction and lets it move away in the other,
as a floor or a wall does. A **remote displacement** prescribes the translations and rotations of a point off the
part that a face follows, rigidly or deformably. The first three are boundary condition types; the
fourth is one command over a reference point, a coupling and a displacement boundary condition, the
definitions [constraints and connectors](constraints-and-connectors.md) describe.

| | |
|---|---|
| **Commands** | `model.boundary_condition.create` (`"type": "frictionless"`, `"type": "cylindrical"`, `"type": "one_sided"`), `model.boundary_condition.remote`, `model.step.activate` |
| **Step procedure** | `"static"`, `"frequency"`, `"buckle"`, `"nonlinear_static"`, `"coupled_temperature_displacement"`; frictionless and cylindrical supports held at zero also `"explicit_dynamic"`; one-sided supports `"nonlinear_static"` only |
| **Solver** | `crates/solver` (`constraints::support_rows`; one-sided: `contact::one_sided`), `crates/explicit` (`system`); the held directions in `crates/model` (`bcs`); CPU, f64 |
| **Method** | Skew supports as linear multipoint constraints, eliminated by transformation (Cook, Malkus, Plesha & Witt 2002, §9.2; Abel & Shephard 1979); one-sided supports as mortar contact with a rigid plane by an augmented Lagrangian (Alart & Curnier 1991; Puso, Laursen & Solberg 2008); remote points by kinematic and distributing couplings (Heirman & Desmet 2010) |
| **Verified by** | `crates/solver/tests/supports.rs`, `crates/solver/tests/one_sided.rs`, `crates/model/src/bcs.rs` (unit tests), `crates/engine/src/cmd/supports.rs` (commands), `crates/io/tests/file.rs` (files) |

## Synopsis

```json
[
  {"command": "model.boundary_condition.create", "params": {
    "name": "Base", "type": "frictionless", "target": {"set": "bottom"}}},
  {"command": "model.boundary_condition.create", "params": {
    "name": "Bore", "type": "cylindrical", "target": {"set": "bore"},
    "origin": [0, 0, 0], "axis": [0, 0, 1], "radial": 0, "tangential": 0}},
  {"command": "model.boundary_condition.remote", "params": {
    "name": "Shaft", "set": "flange", "values": [0, 0, 0, 0, 0, 0.01], "behavior": "rigid"}},
  {"command": "model.step.activate", "params": {
    "step": "Load", "boundary_conditions": ["Base", "Bore", "Shaft"]}}
]
```

## Parameters

**Frictionless support** (`model.boundary_condition.create`, `"type": "frictionless"`):

| Field | Value | Default | Meaning |
|---|---|---|---|
| `target` | `{"set"}` | required | A set of element faces, flat or curved; in a 2D model, element edges. Its other nodes are not held. A reference point is refused. |

**Cylindrical support** (`model.boundary_condition.create`, `"type": "cylindrical"`):

| Field | Value | Default | Meaning |
|---|---|---|---|
| `target` | `{"set"}` | required | The nodes held. A reference point is refused. |
| `origin` | [x, y, z] | required | A point on the axis (a length). |
| `axis` | [ax, ay, az] | required | The axis's direction, any finite non-zero vector. |
| `radial`, `axial`, `tangential` | length \| `null` | free | The displacement held along each direction: away from the axis, along it, and along axis × radial. Left out or `null`, it is free; at least one is given. |

**One-sided support** (`model.boundary_condition.create`, `"type": "one_sided"`):

| Field | Value | Default | Meaning |
|---|---|---|---|
| `target` | `{"set"}` | required | What rests on the support: element faces, flat or curved; in a 2D model, element edges. With `blocked`, also nodes on no face (an edge, single points). A reference point is refused. |
| `blocked` | [bx, by, bz] | the faces' normal | The direction the set cannot move in, any finite non-zero vector. Left out, each face is blocked along its own outward normal. |
| `gap` | length | 0 | How far the set travels in the blocked direction before it touches. |

For example, a foot on a floor: `{"name": "Floor", "type": "one_sided", "target": {"set": "feet"},
"blocked": [0, 0, -1]}`. The nonlinear step's reply and results list the support with the contacts:
which nodes are closed and open, their gap and pressure, and the total force. The reactions of the
step include its force.

**Remote displacement** (`model.boundary_condition.remote`):

| Field | Value | Default | Meaning |
|---|---|---|---|
| `name` | text | required | The name of the reference point, the coupling and the boundary condition it makes. |
| `set` | face or node set | required | The region that follows the point. |
| `values` | [u1, u2, u3, ur1, ur2, ur3] | required | The point's translations along X, Y, Z and rotations about them; `null` leaves one free. |
| `xyz` | [x, y, z] | the centroid of the set's nodes | Where the remote point is. |
| `reference_point` | name | a new point | An existing point to use instead of `xyz`. |
| `behavior` | `"rigid"` \| `"deformable"` | `"rigid"` | Rigid: a kinematic coupling of all six directions, the region moves as a rigid body. Deformable: a distributing coupling of the translations and of the rotations held, the region stays free to deform. |

It replies with the names it made, `{"name", "reference_point", "coupling", "boundary_condition",
"behavior"}`. The three definitions are ordinary ones afterwards: edit, rename or delete them one by
one (the boundary condition first, then the coupling, then the point).

## Theory

### Frictionless support

At every node of the set's faces the translation along the surface's unit normal n is zero,
n · u = 0; the two directions along the surface and every rotation are free. Each face of the set
gives each of its nodes its share of the face's normal:

```text
s_i = ∫ |N_i| n dA
```

For a linear face this is the consistent nodal normal ∫ N_i n dA: the direction in which a
uniform stress state pushes the node through the face (Σ ∫ N_i σ n dA = σ ∫ N_i n dA for an
in-plane isotropic σ), so a frictionless support of a faceted curved surface reproduces the
uniaxial-strain state exactly. A quadratic face's corner weights ∫ N_i dA vanish on a flat face;
the magnitude |N_i| keeps them positive. In a 2D model each element edge gives each of its nodes
its in-plane normal at that node, the tangent dx/dξ there turned by −90°, weighted by
∫ |N_i| dξ |dx/dξ| (half the edge's length at each node of a linear edge): a curved quadratic
edge is held along its normal at each node, not along its chord's.

At each node the shares are grouped by direction, with a feature angle of 30°:

- Two faces whose normals are less than 30° apart, as lines (n and −n are one direction), meet
  smoothly and belong to one group, chained from face to face, so the facets of a curved surface
  meshed finer than 30° are one group. The node is held along the group's summed share, each share
  turned to agree with the face it was reached from (the faces of the set need not face the same
  way, and the two sides of a thin wall do not cancel).
- Faces further apart meet at a sharp edge: each group is held along its own normal. A node on a
  flat or smooth surface is held along one direction, a node on an edge of a block along both faces'
  normals (two directions, in a 2D model a corner of the outline is held in both directions of the
  plane), a node at a block's corner along three, fully held in translation.

30° lies between the mesher's default curvature angle, 22.5° per element along a curved face, and
45°, a chamfer's edge, the gentlest edge parts are commonly designed with: a curved face meshed by
default stays one surface, a chamfer stays two. A curved face meshed coarser than 30° per element
is held along each facet's normal at its nodes, which also holds the motion along the surface
there: mesh it finer. The grouping takes the shares in a canonical order and gives each direction
a canonical sign (only the line matters for n · u = 0), so the order of the faces and the way they
face change no bit of the rows.

### Cylindrical support

For a node x, with a the unit axis and o its point, the offset from the axis is
r = (x − o) − ((x − o) · a) a, and the directions are

```text
e_r = r / |r|,   e_a = a,   e_t = a × e_r
```

Each component given holds e · u = value. A node closer to the axis than 10⁻⁹ of the support's
largest radius has no radial or tangential direction: only its axial component is held there, and
the solve warns with the number of such nodes and the first one. The directions are those of the
undeformed mesh (small displacements), as an inclined symmetry plane's are.

### Remote displacement

The remote point is a reference point with three translations and three rotations. A rigid
region follows it through a kinematic coupling,

```text
u_s = u_r + θ_r × (x_s − x_r)
```

so a prescribed rotation θ about the point moves the face by θ × (x − x_r). A deformable region
is fitted by the point's rigid motion in the least-squares sense over its faces (a distributing
coupling), so the point's reaction is the region's resultant force and moment about it and the
region deforms freely. Components left free leave the point free in them; the coupling still ties
the region to it.

## Algorithm

Each held direction is a constraint row d · u = v with d a unit vector (components below 10⁻¹²,
round-off of a unit vector, are zero, so a direction in a coordinate plane involves no third
translation). The rows join the inclined symmetry planes' ahead of the couplings and ties, in the
step's order, node by node, and the elimination makes the translation with the largest |dₖ|
dependent ([constraints and connectors](constraints-and-connectors.md#elimination)). A node held
twice along one direction (two supports meeting at an edge, or a support and a boundary condition)
gives a redundant row, which is skipped when the values agree and refused when they contradict.

A non-zero value v makes the dependent translation carry a constant v / d_pivot (less the constants
of the dependents its row names), substituted with it wherever it is used, so u = T_f q + T_p u_p +
u_c. The constants are motion that does not depend on the free equations, like prescribed values:
they enter the right-hand side T_fᵀ (f − K (T_p u_p + u_c)), scale with a nonlinear step's load
factor, and are zero in frequency and buckling steps. A model whose rows have no value is solved
exactly as before, bit for bit.

The reaction of a support is reported at the translations it holds: K u − f there, the support's
force on the part along its directions. A degree of freedom the support holds entirely through
couplings (a reference point kinematically coupled to a supported face, and the other nodes coupled
to that point) reports its K u − f too, whatever the order the constraints are eliminated in: a
load on such a point, which has no stiffness to meet it, is part of the support's reaction.

## Output

The supports add no output of their own: the displacements, the reactions at the held nodes
(`reaction`, and `reaction_total`) and, for a remote displacement, the reference point's motion
and reaction (forces and moments about it) in `reference_points`.

### One-sided support

The set may move away from the stop but not past it: with b the blocked unit direction, g₀ the gap
and p the pressure the stop puts on the set,

```text
g = g₀ − b · u ≥ 0,   p ≥ 0,   p g = 0
```

This is frictionless contact with a rigid plane, and it is solved as [contact](contact.md) is: the
gap and the pressure are weighted over the faces with contact's multiplier basis, the pressure is
p = ⟨λ − ε g⟩ with ⟨x⟩ = max(x, 0), and the multipliers λ take the pressures until every closed node
is within 10⁻⁷ of its element's thickness of the stop. The plane is flat and fixed, so the gap is
linear in the displacements in small and in large displacements, and its integrals are found once.

The weighting is what makes quadratic elements work. Under an even pressure the corner nodes of a
tri6 face carry no force and those of a quad8 face are pulled (∫ N_i dA = −A/12), so a rule that
opens each node whose own reaction pulls would lift them off a support that presses evenly.

A node on no face of the set carries a force instead of a pressure, by the same law at the node.
Its reported pressure is zero, since it has no area; its force is in the reaction.

A stop has one direction at each node. Faces that meet at an edge (normals more than 30° apart)
need one support per side, or a direction.

## Verification

`crates/solver/tests/one_sided.rs`, against closed forms:

| Case | Reference | Tolerance |
|---|---|---|
| A block pressed evenly on its base, with a direction and with the normal, small and large displacements (hex8, hex20, tet4, tet10, wedge6) | Uniform stress, every node closed, reaction p A | 10⁻⁶, large displacements 10⁻⁵ |
| A sprung bar pushed on, pulled off and moved across a gap (the same elements) | Two springs side by side; lift-off by F / k with no reaction | 10⁻⁴ |
| A column pressed at an eccentricity e inside and outside the kern of its base (hex20, tet10, hex8) | All closed for e < b/6, part open beyond; force and moment balance | 10⁻⁶ |
| A beam on three rests, loaded near one end (hex20) | Statics: the far rest lifts, the others share the load equally | 10⁻⁶ |
| A tube under internal pressure in a rigid bore (hex8, hex20, tet10) | Lamé with u_r(b) = 0; a frictionless support | 3 % of the pressure, 2 % of the displacement |

`crates/solver/tests/supports.rs`, against closed forms:

| Case | Reference | Tolerance |
|---|---|---|
| A block on a frictionless base against two frictionless walls under a pressure p, the inside nodes moved off the grid (hex8, hex20, tet4, tet10, wedge6) | Uniaxial stress σzz = −p, u = (ν p x / E, ν p y / E, −p z / E) | 10⁻¹⁰ of the displacement, 10⁻⁹ p |
| The same block with one frictionless support over its three walls (edges held along both normals, the corner along all three; hex8, hex20, tet4, tet10, wedge6) | The same uniaxial stress state | 10⁻¹⁰ of the displacement, 10⁻⁹ p |
| A quarter tube in a frictionless sleeve over a frictionless core on a frictionless base (curved faces; hex8, tet4, wedge6) | Uniaxial strain ε = −p (1 + ν)(1 − 2ν) / (E (1 − ν)), σrr = σθθ = −p ν / (1 − ν) | 10⁻¹⁰ of ε, 10⁻⁹ p |
| A thick tube under internal pressure, its ends held axially and tangentially by a cylindrical support, radially free (hex20) | Lamé in plane strain (Timoshenko & Goodier 1970, §33) | 0.3 % of u_r(a), 3 % of σθ(a) |
| The bore of a thick tube expanded by a cylindrical support's radial value δ | u_r = A r + B / r, σr(b) = 0, u_r(a) = δ | δ to 10⁻¹², u_r to 0.3 % |
| A frequency step with a cylindrical value | The modes of the support held at zero | bit for bit |
| A loaded block held by a remote point, rigid and deformable | Reaction force −F and moment −(c − x_r) × F | 10⁻⁹ |
| A loaded remote point kinematically coupled to the frictionless base of a cube between two frictionless walls, the top under a pressure (hex8) | Reaction total −(F + pressure force), the point's reaction −F | 10⁻⁹ |

`crates/model/src/bcs.rs` checks the held directions themselves: one along the normal on a flat
face, two on a 90° edge (the exact ridge of (±1, 0, 1), the same in any order and sign of the faces)
and on a 45° chamfer, three at a corner (a hex20 cube held on all six faces: 3 directions at each of
its 8 corners, 2 at each of its 12 mid-edge nodes), the bisector of two faces 10° apart, the radial
direction on a cylinder faceted by curved quad8 faces (15°) or flat quad4 faces (22.5°) and both
facets' normals at 45°, and in 2D (plane and axisymmetric) the edges of an outline (both directions
at its corners) and the curved quad8 edges of a bore (radial).

`crates/engine/src/cmd/supports.rs` runs the commands: a rigid remote translation and a rigid
remote rotation of an otherwise free bar (rigid motion, no stress, no reaction), the remote point's
reaction balancing a pressure for both behaviours, the frictionless patch test through
`model.boundary_condition.create`, and a cylindrical support holding all three components at zero
against `fixed`.

## Limitations

- One-sided supports act in nonlinear static steps only. Every other structural step refuses them,
  as do arc-length control and the grid solve. They have no friction. A step that continues another
  must have the same ones active.
- A part that only rests on a one-sided support still needs its sideways motion held. If the load
  tips it over or lifts it off altogether, nothing holds it and the step fails.
- The decks (Abaqus, Nastran, LS-DYNA) do not write frictionless, cylindrical or one-sided supports yet: each
  writer refuses them by name. A remote displacement is written, as the reference point, coupling
  and boundary condition it is made of.
- Explicit dynamics takes frictionless and cylindrical supports held at zero only; a non-zero
  cylindrical value is refused there.
- The directions are those of the undeformed mesh: under large rotations (a nonlinear step with
  nonlinear geometry) a support holds the original directions, not the rotated ones.
- At a node where a finely faceted surface turns gradually through more than 30° (the apex of a
  cone meshed with many thin facets), the faces chain into one group and the node is held along
  their summed normal only.
- The glyphs in the viewport do not draw the new supports yet.
- Displacements in a general local frame are not a boundary condition type yet (#980).

## Implementation

- `crates/model/src/bcs.rs`: `BoundaryCondition::Frictionless`, `BoundaryCondition::Cylindrical` and
  `BoundaryCondition::OneSided`, their checks, and `BoundaryCondition::held_directions` (the nodal normals and the cylindrical
  directions, shared by every solver).
- `crates/solver/src/constraints.rs`: `support_rows`, and the constants of rows with a value in
  `Reduction`.
- `crates/solver/src/contact/one_sided.rs`: one-sided supports as contact with a rigid stop.
- `crates/explicit/src/system.rs`: the held directions as velocity constraints, like inclined
  symmetry planes.
- `crates/engine/src/cmd/supports.rs`: `model.boundary_condition.remote`.

## References

- P. Alart, A. Curnier, *A mixed formulation for frictional contact problems prone to Newton like
  solution methods*, CMAME 92:353–375, 1991.
- M. A. Puso, T. A. Laursen, J. Solberg, *A segment-to-segment mortar contact method for quadratic
  elements and large deformations*, CMAME 197:555–566, 2008.
- R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element
  Analysis*, 4th ed., Wiley 2002, §9.2.
- J. F. Abel, M. S. Shephard, *An algorithm for multipoint constraints in finite element analysis*,
  IJNME 14(3):464–467, 1979.
- G. H. K. Heirman, W. Desmet, *Interface reduction of flexible bodies for efficient modeling of body
  flexibility in multibody dynamics*, Multibody Syst. Dyn. 24(2):219–234, 2010.
- S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, §33.
