# Static analysis on a grid

`solve.static.grid` solves a linear static step for one body of the open design, or for several
held to each other by bonds, with no volume mesh, by the finite cell method. Each body's surface
is triangulated and embedded in a grid of cubic cells; every cell that holds material carries
shape functions of a chosen polynomial degree, and the equilibrium is integrated over the bodies
only. The step's boundary conditions and loads act on whole faces of the bodies. What the
command cannot solve is refused by name, and whatever the solver did other than what was asked
is in the reply. The result is kept as the step's, on the bodies' surfaces: the results display
draws it, and probes and reaction sums read it.

| | |
|---|---|
| **Commands** | `solve.static.grid` |
| **Step procedure** | `{"type": "static"}` |
| **Solver** | `crates/fcm` (CPU, f64), with the sparse matrix, ordering and Cholesky factorization of `crates/solver` |
| **Method** | finite cell method (Parvizian, Düster & Rank 2007; Düster et al. 2008); multi-level hp refinement (Zander et al. 2015); supports by Nitsche's method (Nitsche 1971; Ruess et al. 2013); conjugate gradients with a two-level additive Schwarz preconditioner (Toselli & Widlund 2005; Pavarino 1993) stopped by Arioli's criterion (Arioli 2004) |
| **Verified by** | `lame-cylinder-grid`, `cantilever-grid`, `compound-cylinder-grid`; `crates/engine/src/cmd/static_grid/tests.rs`, `crates/engine/src/cmd/static_grid/tests/bodies.rs`, `crates/engine/src/cmd/static_grid/sampled/tests.rs`, `crates/engine/src/results/grid_tests.rs`; `crates/fcm/tests/{patch,hydrostatic,lame,turning,benchmarks,hole,bracket,gap,tray,corpus,iteration}.rs` |

## Synopsis

```json
[
  {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Pipe"}]}},
  {"command": "model.set.create", "params": {"name": "bore", "geometry": [{"body": "Pipe", "face": "F2:side:a2"}]}},
  {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Pipe", "face": "F2:side:l2"}]}},
  {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Pipe", "face": "F2:side:l1"}]}},
  {"command": "model.set.create", "params": {"name": "ends", "geometry": [{"body": "Pipe", "face": "F2:start"}, {"body": "Pipe", "face": "F2:top"}]}},
  {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
  {"command": "model.section.create", "params": {"name": "pipe", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
  {"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
  {"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
  {"command": "model.boundary_condition.create", "params": {"name": "sz", "type": "symmetry", "target": {"set": "ends"}, "plane": "z"}},
  {"command": "model.load.create", "params": {"name": "p", "type": "pressure", "set": "bore", "magnitude": 100}},
  {"command": "model.step.create", "params": {"name": "Pressure", "procedure": {"type": "static"},
    "boundary_conditions": ["sx", "sy", "sz"], "loads": ["p"]}},
  {"command": "solve.static.grid", "params": {"at": [[10, 0, 2.5], [20, 0, 2.5]]}}
]
```

## Parameters

### `solve.static.grid`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only static step | the step to solve; with several static steps and none named: "name the step: the model has static steps …" |
| `body` | body name | `bodies` | one body to solve |
| `bodies` | 1 to 64 body names | the only body of the open design; of several, every body a section is assigned to (a warning names the others) | the bodies to solve, held to each other by the model's bonds ([Several bodies](#several-bodies)); not with `body` |
| `find_bonds` | `true`, `false` | `true` | where no bond of the model joins any two of the bodies solved, they are bonded where their faces are found to touch; one such bond, and nothing is searched for ([Several bodies](#several-bodies)); `false` solves them as the model has them |
| `cell_size` | a length, 10⁻⁴ to 2 of each body's bounding-box diagonal | a twentieth of each body's diagonal | the size of the grid's cubic cells |
| `degree` | 1 to 8 | 3 | the polynomial degree of the shape functions of every cell |
| `basis` | `"tensor"`, `"trunk"` | `"tensor"` | the full tensor product, (p + 1)³ modes a cell, or its trunk space: fewer unknowns a cell, less accurate degree for degree |
| `refine` | 0 to 6 | 1 | levels by which a cell is divided into eight where the surface in it is curved more tightly than its degree resolves |
| `adapt` | 0 to 6 | 0 | rounds of solving, dividing the cells the solution is least resolved in, and solving again; each round is a whole solve |
| `settle` | 0 to 1 | 0 | the rounds of `adapt` end once one changes the strain energy U by no more than √\|ΔU/U\| ≤ `settle`; at 0 every round runs but one that changes nothing |
| `gaps` | `"open"`, `"joined"` | `"open"` | `"open"`: material on the two sides of a gap narrower than a cell is kept apart; `"joined"`: such a gap is solved as if closed wherever a cell reaches across it |
| `gap_levels` | 0 to 6 | 0 | levels by which the cells where a narrow gap ends are divided; not used with `"gaps": "joined"` |
| `solver` | `"auto"`, `"factor"`, `"iterate"` | `"auto"` | `"auto"`: factored where the factor fits `max_factor_entries`, iterated on by conjugate gradients where it does not; `"factor"` refuses a factor that does not fit; `"iterate"` iterates whatever the size |
| `tolerance` | a length, 10⁻⁵ to 1 of each body's diagonal | see below | the chordal tolerance of the bodies' triangulations |
| `at` | up to 10 000 points `[x, y, z]` | none | points at which the reply gives the displacement and the stress |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | cap on the unknowns; may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000, or more with memory | 400 000 000 | cap on the factor's entries, as for `solve.static` ([Linear solvers](linear-solvers.md#memory-limits)) |
| `threads` | 1 to 256 | the session's | changes the time, never the result |

The model, the solver and the result are in SI; the parameters and the reply are in the display
units ([Units](../../units.md)).

**The default tolerance.** The solver knows the body by its triangles alone, so cells as small
as the facets of a curved face see the facets. The default keeps the facets five to the edge of
the smallest cell (`FACETS_A_CELL`) at the tightest radius R those cells resolve; a chord of
length c on a radius R lies c² / 8R from the arc, to first order:

```text
finest    = cell_size / 2^min(refine + adapt + gap_levels, 6)    (gap_levels counts with "gaps": "open" only)
tolerance = finest · turn / (8 · 5²),  kept between 10⁻⁵ and 10⁻³ of the diagonal
```

`turn` is the cell's size over R, one over the cells a radius in the table under
[Theory](#theory). With every default and the diagonal d this is d/40 · ¼ / 200 = d / 32 000.

**The material.** Each body takes the isotropic elastic constants, and the density, of the
material of its solid section: the one section on a set that names the body
(`{"geometry": [{"body": …}]}`). No such section, or more than one, is an error. Plastic,
hyperelastic and temperature-dependent data are left out, with a warning.

### Several bodies

Each body is solved on a grid of its own, with its own cell size (a twentieth of its own
diagonal unless `cell_size` gives one for all) and its own triangulation, and all of them in one
system. A bond (`interaction.bond`) holds two of them to each other where its two sets of faces
lie on each other: `"bonded"` shares every component of the displacement, `"sliding"` only the
component across the faces. A face of a sliding bond that lies on a cylinder, a sphere, a cone or
a torus slides across that surface, as the kernel gives it, and not across its facets, whose
normals a round face has not: a pin slides and turns in its hole. A bond's `tolerance`, how far
apart the faces may be and still touch, is twice the larger chordal tolerance of the two bodies'
triangulations unless the bond gives one: two triangulations of one surface lie apart by at most
the sum of their chordal tolerances. It is at most the smallest cell of either body.
`interaction.bond.find` finds the faces that touch.

**Bodies with no bond.** Where no bond of the model joins any two of the bodies solved, the
solve looks for the faces that touch itself (`find_bonds`, on unless given as `false`) and
solves the bodies bonded there: one `"bonded"` bond for each pair of bodies that touch, of all
the faces of each that touch the other. It finds them as `interaction.bond.find` does, on the
triangulations it solves with and for each pair of bodies within the tolerance above, twice
the larger chordal tolerance of the two; a face that stands on another, the wall of a hole on
the face the hole ends at, is not found with it. The reply lists each bond found under `bonds`,
with `found` true, its faces and the area it joins, and a warning says that the bonds were
found. With one bond of the model between any two of the bodies solved nothing is searched for,
not between the others either, and the bonds are the model's alone; so a body that is to slide
on one neighbour and to be bonded to another has both bonds in the model. A body that touches
none of the others is solved on its own and needs supports of its own; a warning says which do
(the first eight by name), or that no two of the bodies were found to touch.

Nothing of the search is kept in the model. `interaction.bond.find` with `create` makes such
bonds the model's, where one can be made sliding or one of several left out. It does not copy
those of a solve: it searches again, among every body of the design unless `bodies` names them,
on the triangulations of a solve left at its defaults, and within one `tolerance` for every pair
or, with none given, that of those defaults. So call it once for each bond the reply lists, with
the bond's two bodies and its `tolerance`, and compare the faces it finds with those of the
reply. The next solve takes the model's bonds alone; once the last of them is deleted it
searches again, unless `find_bonds` is `false`.

Each set of a bond names faces of one body solved, and the two sets two different bodies. A
bond whose sets name only bodies that are not solved is left out, with a warning; a bond, or a
set of the step, that names a body solved and one that is not is refused. A step whose supports
and bonds leave a body free to slide or to turn is refused, naming the motion, as are rounds of
`adapt`. The solver numbers the bodies in the order of `bodies` (of the design, without it),
and its messages are followed by the names of the numbers.

### Boundary conditions and loads that act

Each acts on a set of geometry faces of the bodies solved: whole faces, and nothing else. Gravity
is the one exception: it acts on a set of whole bodies, or with no set on every body solved.

| Definition | Acts as |
|---|---|
| `fixed` | the three displacement components of the faces held at zero |
| `displacement` | the given values of u1, u2, u3 (`null` free); rotations are left out with a warning ("a solid has none"), and a condition that prescribes rotations only is refused |
| `symmetry`, `plane` `x`, `y` or `z` | the displacement component along that axis held at zero |
| `antisymmetry`, `plane` `x`, `y` or `z` | the two displacement components across that axis held at zero |
| `frictionless` | on a plane face normal to X, Y or Z: the component along the normal held at zero |
| `force`, `distribution` `total` | the total spread evenly over the area of all the set's faces together, on every body they are of |
| `traction` | a force per area on the faces, in the global axes |
| `pressure` | uniform, positive pushing into the body |
| `gravity` | ρ a on every body solved; with a `set`, one of whole bodies (a body the set does not name is not loaded; a set of some bodies solved and some not is refused, and one of no body solved loads none, with a warning); needs the density of each material it loads |

Two boundary conditions that prescribe different values for one component of one face are an
error, as is a step that holds a body solved on its own nowhere. A step that neither loads the
bodies nor moves a support is solved, with a warning.

## Theory

The body Ω is embedded in a Cartesian grid, and the weak form is integrated over the body only.
The grid needs to know one thing about the geometry: whether a point is inside (Parvizian,
Düster & Rank 2007; Düster et al. 2008). With t(u) = σ(u) n the traction on the supported faces
Γ, g the prescribed value and i the prescribed components:

```text
a(u, v) = ∫_Ω ε(v) : C : ε(u) dV + α ∫_(cut cells \ Ω) ε(v) : C : ε(u) dV
          − ∫_Γ tᵢ(u) vᵢ dΓ − ∫_Γ tᵢ(v) uᵢ dΓ + β ∫_Γ uᵢ vᵢ dΓ
l(v)    = (loads) − ∫_Γ tᵢ(v) gᵢ dΓ + β ∫_Γ vᵢ gᵢ dΓ
```

**Fictitious stiffness.** The volume of a cut cell outside the body has the material's stiffness
times α, which keeps the unknowns of a cell that holds little material determined. α is 100
times the pivot tolerance of the sparse Cholesky factorization, 10⁻⁸ (`Options::FICTITIOUS`).
Where a nearly incompressible material leaves the system singular to working precision at that
fraction, the step is solved again with a hundred times the fraction, at most up to
α (λ + 2μ) / 2μ, and the reply says so.

**Supports.** Shape functions do not vanish on the body's surface, so a prescribed displacement
cannot be set on unknowns. The three surface terms impose it weakly on the face's own triangles
(Nitsche 1971; Ruess et al. 2013); they vanish for the exact solution, so the method is
consistent for any β. β is computed for each cell and not chosen: β = 2Λ, with Λ the largest
eigenvalue of H x = Λ V x, H the matrix of ∫ tᵢ(u) tᵢ(v) dΓ over the cell's supported pieces
and V the cell's stiffness (Embar, Dolbow & Harari 2010); every β > Λ keeps the form positive.

**Shape functions.** The two linear functions and the integrated Legendre polynomials of degree
p along each axis (Szabó & Babuška 1991), as their full tensor product or as the trunk space:
the modes whose degrees sum to at most p, the two linear functions of an axis not counted (74
instead of 216 modes a cell at degree 5).

**Refinement at curved faces** (`refine`). A cut cell across which the surface turns more than
its degree resolves is divided into eight, with the cells of its level that share a face with
it, level by level. The turning is the cell's size times the largest curvature of the surface in
it, estimated from the facets: on a fillet or a hole, the cell's size over the radius. A sharp
edge and a flat face divide no cell. The cells of all levels carry one conforming basis with no
constraints at hanging faces (the multi-level hp method, Zander et al. 2015); the degree is the
same on every level. A cell resolves a radius of curvature of this many cells:

| Degree | 1 | 2 | 3 | 4 | 5 | 6 to 8 |
|---|---|---|---|---|---|---|
| Cells a radius, `"tensor"` | 32 | 16 | 4 | 2 | 2 | 2 |
| Cells a radius, `"trunk"` | 32 | 16 | 4 | 4 | 4 | 2 |

Each is the coarsest of 1, 2, 4, … cells a radius at which the stress on a spherical cavity in a
body pulled along one axis is within 2 % of its closed form wherever the grid lies (Goodier
1933; asserted at degrees 1 to 5, and 2 to 6 for the trunk space, by `turning.rs`).

**Cut cells.** The material in a cut cell is a polyhedron. Its Legendre moments are integrated
from the surface's triangles in the cell by the divergence theorem (Mirtich 1996; Sudhakar,
Moitinho de Almeida & Wall 2014): exactly for the triangulated body, to rounding. A cell that
this does not decide with certainty is integrated by quadrature instead.

**Narrow gaps** (`gaps`). One polynomial a cell would join material that the cell holds in
separate pieces: the gap would be welded shut wherever a cell reaches across it. With `"open"`
each piece has shape functions of its own on the cell (Hansbo & Hansbo 2004), and two cells
share the functions of the face between them only where material goes on through it. Where a gap
ends, the cell there still holds the two sides together over its own length; `gap_levels`
divides such cells while they are more than 2 widths of the gap across (`Options::GAP`). The
width of a gap is the least distance between pieces of surface of its two sides that face each
other, their normals more than a right angle apart: a wall that goes on from one cell into the
next is no gap, nor is a corner that opens by a right angle or wider.

**Rounds that follow the solution** (`adapt`). The indicator of a cell is the strain energy of
what only the functions of the highest degree carry in it (Szabó & Babuška 1991), or the cell's
whole strain energy where that is less, and at degree 1. A round divides the cells that carry
one half of the indicator's sum, largest first (Dörfler 1996), and solves again. The indicator
ranks the cells of one solution; it is not a measure of the error.

**Solution.** The system is factored by the sparse Cholesky factorization of
[Linear solvers](linear-solvers.md). Where it is iterated on, the unknowns every element has to
itself are eliminated exactly (static condensation; Guyan 1965; Wilson 1974) and the others are
found by conjugate gradients with an additive Schwarz preconditioner of two levels (Toselli &
Widlund 2005): the linear functions of every level of the grid, factored sparsely, and one dense
block for the elements around every vertex (Pavarino 1993). From the tenth step on the iteration
stops at ν ≤ η² ξ, with ν the sum of the last ten terms γ (r, z) of the iteration, ξ the sum of
all of them and η² the fictitious stiffness of the step (Arioli 2004, with the sums of Strakoš &
Tichý 2005). ν is an estimate of the error and no bound of what is left of it.

## Algorithm

1. **Select and check.** The parameters; the bodies named, the only body of the open design, or
   every body a section is assigned to; the step named, or the only static step. A model with contacts, ties, couplings, point masses
   or springs is refused, naming them, as is one with initial fields (an initial stress or
   temperature is given at the nodes of a mesh) and a step with a load or boundary condition
   that follows an amplitude (a static step has no time). The material of each body is that of
   its solid section.
2. **Surface.** The cell size and the tolerance are checked against each body's bounding-box
   diagonal, and each body is triangulated within the tolerance into a welded, closed,
   face-tagged surface; one that cannot bound a solid is an error.
3. **Supports and loads.** The step's boundary conditions become prescribed components of faces,
   one support a face; its loads become forces, tractions and pressures on faces, and gravity;
   the model's bonds become the faces of two bodies that touch, and with none between the
   bodies solved the faces that touch are found and bonded.
4. **Grid** (`fieldcraft_fcm::solve`; `fieldcraft_fcm::solve_assembly` for several bodies). Cubic
   cells over each surface's bounding box. A cell a
   triangle reaches into is cut; any other is inside or outside by its centre, by the winding
   number of the surface. Both are decided by exact predicates.
5. **Divide and integrate.** Cells are divided at curved faces (`refine`) and where gaps end
   (`gap_levels`), to level 6 at most. Every cell that holds material is integrated, and the
   supports and loads over the triangles of their faces; all is assembled in a fixed order.
6. **Solve** by factorization or iteration (`solver`). The iteration may take as many steps as
   cost the multiplications of factoring its own system; one that has not stopped by then gives
   way to that factorization, or to a refusal where its factor does not fit. Before the solve
   fails for size or for a singular system it falls back: on fewer levels where gaps end, on
   the pieces joined, on a larger fictitious stiffness.
7. **Rounds** (`adapt`). Each divides and solves again. The rounds end when those asked for are
   done, when one has settled, when no cell is left to divide, or when one would pass a limit
   or could not be solved: that round is left out and the solution before it stands.
8. **Sample** (`sampled`). The bodies' triangulations, as one, are refined until no side is
   longer than the size of the cell of its own body at either of its ends over the degree, the spacing at which a cell's
   polynomial is read well. In rounds, each halves every side that is longer and the longest
   side of every triangle that has a side halved (longest-edge refinement, Rivara 1984), and
   divides every triangle into two, three or four by joining the midpoint of its longest side
   to the opposite corner and to the midpoints of its other halved sides (Rivara and Iribarren
   1996), so the triangulation stays conforming. Halving only the sides that are too long would
   not end: beside a side too short to halve, a fine corner draws new sides as long as the
   last. A round runs only while it keeps the points within 250 000, and at most 64 rounds run;
   a warning says when either stops it short.
9. **Read.** Displacement and stress at every point of the refined triangulation, for the result
   kept and the two largest values, and at the points of `at`; the reaction of every supported
   face; the totals.

Every step is bounded: at most 6 levels and 6 rounds, 4 000 000 cells of the grid, 180 000 000
entries of the stiffness, `max_dofs` unknowns and `max_factor_entries` entries of a factor. A
step past one of them is refused as "limit reached: …", and a system that stays singular as
"the stiffness is singular to working precision …". Everything is summed in a fixed order, so
the result is the same bit for bit on any number of threads. The command changes nothing in the
model; it keeps its result as the step's ([The result kept](#the-result-kept)).

## Output

The reply (in the display units, with a `units` map):

| Key | Meaning |
|---|---|
| `step`, `bodies`; with one body `body`, `material` | what was solved |
| `cell_size`, `degree`, `basis`, `refine`, `tolerance` | as solved, defaults filled in |
| `adapt`, `settled` | the rounds that were solved, and the change of the strain energy in the last, (U − U_before) / U (`null` without a round) |
| `gaps` | `"open"`, or `"joined"` when asked for or when the pieces had to be joined |
| `triangles` | triangles of the body's surface |
| `samples` | points the result is sampled at: the vertices of the triangulation and those added between them (step 8) |
| `unknowns`, `stiffness_entries`, `factor_entries` | the system, of all the bodies; `factor_entries` are those of the preconditioner's factors where the iteration gave the solution |
| `cells` | `grid`: cells along X, Y and Z; `inside` the body and `cut` by its surface (of any level, not divided); `levels`: cells that hold material and are not divided, by level from the grid's own; `split`: cells that hold material in separate pieces; `at_gaps`: cells added where gaps end; `smallest_fraction`: the smallest fraction of its volume that a cut cell holds in material |
| `solved_by` | `"factorization"`, also where an iteration gave way to it (`fallbacks.refactored`), or `"iteration"`, also where the iteration had nothing left to find and took no step (every shape function a single cell's own, or no load on the others) |
| `iterations`, `iteration_error`, `iteration_condition` | the iteration's steps (0 when the system was factored without one, and when the iteration had nothing to find); its estimate ν / ξ at its last step, no bound of the error left; the ratio of the extreme Ritz values of its steps, at most the condition number of the preconditioned matrix. The last two are `null` unless `solved_by` is `"iteration"` |
| `max_von_mises`, `max_displacement` | the largest over the points the result is sampled at, as the contour shows them: `value`, where it is (`at`, the `body` and the `face`), and the `fraction` of its cell's volume that holds material; `null` when no point is in a cell that holds material |
| `reactions` | per supported face: `body`, `face`, `force` |
| `applied_total`, `reaction_total` | force sums along X, Y, Z; a component at or below 10⁻⁹ of the sum of the forces' magnitudes is set to 0 |
| `volume`, `surface_volume` | the volume the cells hold, and the volume the surface encloses: the difference is the error of the cells' integration |
| `strain_energy` | ½ ∫ σ : ε dV over the bodies |
| `points` | per point of `at`, read on the first body whose material holds it, or where none does (a point on a surface) on the first whose cells hold it: `at`, `body`, `displacement`, `stress` (xx, yy, zz, xy, xz, yz), `von_mises`, `fraction`; all but `at` are `null` where no cell holds it |
| `parts` | with several bodies, what is each body's own: `body`, `material`, `cell_size`, `adapt`, `settled`, `gaps`, `tolerance`, `triangles`, `unknowns`, `cells`, `volume`, `surface_volume`, `fallbacks`; with one body these are keys of the reply |
| `bonds` | with several bodies, each bond solved: its `name` (of a bond found, the names of its two bodies: `"Base to Cap"`), whether it was `found` where faces touch and is none of the model's, its `grip` (`"bonded"` or `"sliding"`; a bond found is bonded), the `body` and the `faces` it names on each side (`first`, `second`), its `tolerance` and the `area` it joins |
| `fallbacks` | what the solver did other than what was asked: counts, yes or no, and the `fictitious` stiffness it solved with (below) |
| `warnings` | each fallback that happened in words, and what was left out |

### Fallbacks

| Key | What it says | What follows, and what to do |
|---|---|---|
| `fictitious` | the fictitious stiffness the solution was computed with; above 10⁻⁸ when the system was singular to working precision at that (a nearly incompressible material) | read `fraction` with a stress: the stress of cells that hold little material is less accurate for it |
| `joined` | `true`: with its narrow gaps open the body has a piece of material that nothing holds, and it was solved with them joined wherever a cell reaches across one | the result is that of `"gaps": "joined"`, and `gaps` in the reply says so |
| `dropped_gap_levels` | levels of `gap_levels` given up: with them the step passed a limit | `holding_cells` counts what is left held together |
| `left_out` | `true`: a round of `adapt` was left out, too large or not to be solved | the result is that of the rounds in `adapt` of the reply |
| `refactored` | `true`: the iteration used up its steps before it settled, and the system was factored after all | nothing: the solution is the factorization's |
| `turning_cells` | cut cells that hold surface curved more tightly than they resolve after the levels of `refine`: the stress there is not resolved | more levels of `refine`, or smaller cells |
| `holding_cells` | cells that, where a narrow gap ends, still hold its two sides together over more than 4 widths of the gap | more `gap_levels`, or smaller cells |
| `unmeasured_cells` | cells in which the width of a gap could not be measured within the work allowed | a gap there may be closed at its end, and may be missing from `holding_cells` |
| `unplaced_pieces` | pieces of surface that bound material too thin to be told from none and were put with the largest piece of their cell | the result has a guess in it: the two sides of a gap may be joined there |
| `depth_limited_cells` | cut cells integrated by an octree that stopped at its depth where the surface is curved | their stiffness is approximate |
| `bounded_parameters` | Nitsche parameters that are twice a bound of their eigenvalue and can be well above what is needed | the supports are less accurate in those cells; it never costs stability |
| `unsettled_parameters` | Nitsche parameters from an eigenvalue iteration that used its steps up before it settled | nothing: each is shown to exceed its eigenvalue, as every parameter is; it has no sentence in `warnings` |

Every other key has its sentence in `warnings` when it happened (with several bodies, after the
name of the body it is of), as have a material solved with
its elastic constants alone, rotations left out, a step that deforms nothing, points the result
is sampled at that are in no cell that holds material, and a sampling that a cap stopped short.

### The result kept

The solve keeps its result as the step's, as `solve.static` does, at the points it is sampled at
(step 8), labelled from 100 000 000 up so that no label is a mesh node's. Each point has the
displacement and the stress of the cell that holds it; a point in no cell that holds material
has none, and the triangles at it are drawn in the colour of a missing value.

- The results display draws it on the bodies' surfaces, with the contour and the deformed shape
  as for a mesh solve, and with lines where faces of a body meet. The other bodies and the
  imported surfaces shown are drawn beside it as their geometry, without their meshes. A body of
  the result that is hidden is left out of it; while every one of them is hidden, the model is
  drawn instead. A section closes its cut in the colour of a missing value.
- `solve.probe` reads it `at` points (the sampled point nearest each, with its `body`, its
  `face` and its `distance`) or at the `nodes` its replies name; a `set` or `elements` are refused.
- `results.reactions` sums the reactions of the supported faces, over every set of faces asked
  for and in all, with no moment: where on a face its reaction acts is not kept.
- `results.export.csv` writes both, a probe's points with their bodies and faces.
- `results.path`, `results.linearize`, `results.xy`, `results.export.vtu` and
  `model.initial_field.map` read a result through a mesh's nodes and elements and refuse it,
  naming the body.
- The model file does not keep it: once the model is reopened, the step has no result until
  `solve.static.grid` is run once more.
- It goes stale on the same rule as a mesh solve's result, after an edit of anything the step
  reads: the step and the loads, supports and sets it uses, every material and section, the
  model's mesh (its nodes and elements, though the grid solve does not use them), connections
  such as bonds, ties, contacts and springs, and the files the design and imported meshes come from.
  A design edit (a defeature, a partition, a face merge or split, another design opened) leaves
  it stale too: it rebuilds the whole design, even when it changes another body. Other edits,
  such as one to another step or a mesh seed, leave it current, and undo brings it back. An
  edit of a command older than the undo history keeps replays the model from the start, which
  builds the design again: that leaves it stale too.

### In the app

The form shows the step, the body or the bodies, whether bonds are found for bodies that have
none, the cell size and the adaptive rounds. The other parameters are under Advanced, folded until it is opened; a script, the command line and
the control channel take every parameter as before.

The help of the cell size, the adaptive rounds, the refinement levels and the chordal tolerance
shows a small picture of what the setting does with its words, on resting on the field's name
or on its help icon. The pictures are drawn by the app in the theme's colours and are no files.

When the solve ends, the results display opens on the result, and the panel shows the reply's
summary:

- the step, the body and its material (with several bodies, a table of them with their cell
  sizes and unknowns);
- the two peaks, each with the point it is at and the face it is on in the words the forms name
  a face by ("Face 3 · end"), and for the stress how much of its cell holds material, since a
  peak in a cell that is mostly empty is the least resolved;
- the applied force and the reaction, and the reaction of each supported face;
- the cell size, the degree, the levels and the rounds the solve ran with, the unknowns, what it
  was solved by, the volume the cells integrate beside the volume of the body, and the strain
  energy;
- the bonds with the area each joins, headed "Bonds found" when the solve found them where
  faces touch, and the warnings, which say what the solver did other than what was asked.

Everything else of the reply is under Details. The summary's card is above the results card and
takes the height that card leaves of their column: its first rows in a high window, and in a low
one its header alone.

## Verification

| Case | Reference | Tolerance | Test |
|---|---|---|---|
| Lamé thick cylinder, plane strain: a quarter tube built from its design, solved with every default | theory (Timoshenko & Goodier 1970, §28) | u_r at the bore and outside 0.1 %, σ_θ at the bore 1 %, reaction 10⁻⁹ | `lame-cylinder-grid` |
| Cantilever under a tip load, L/h = 10: a bar built from its design, solved with every default | theory (Timoshenko & Gere; Cowper 1966) | tip deflection 0.5 %, reaction 10⁻⁹ | `cantilever-grid` |
| Block in tension held by a symmetry, a displacement and a frictionless support: stress, stretch, reactions, volume, strain energy, on the surface and at points | theory (Timoshenko & Goodier 1970) | stress 5 · 10⁻³, displacement and strain energy 10⁻³, reaction 10⁻⁶, volume 10⁻⁹ | `a_block_in_tension_has_the_uniform_stress` |
| Gravity: the held end carries ρ g V | theory | applied 10⁻⁹, reaction 10⁻⁶ | `gravity_loads_the_volume` |
| The defaults: cell size, one level, the tolerance's floor; a total force and its reaction | exact arithmetic | 10⁻¹², reaction 10⁻⁶ | `the_defaults_solve_a_bent_block` |
| A round left out for the cap on the unknowns; cells the levels do not resolve on a rod | the first solve; counts above 0 | exact | `the_reply_says_what_the_solver_fell_back_on` |
| Every fallback has its count and its sentence | — | exact | `every_fallback_has_its_count_and_its_sentence` |
| The form starts with the command's defaults: the same reply with the form's values as with none | — | exact | `the_form_starts_with_the_defaults` |
| Refusals leave the model as it was; a cancelled solve stops; hostile parameters | — | no panic, no internal error | `what_the_grid_cannot_solve_is_refused`, `a_cancelled_solve_stops`, `hostile_params_never_panic` |

The solver's own tests (`crates/fcm/tests`) check the method below the command: patch tests,
exact but for the fictitious stiffness, and the same result on any number of threads
(`patch.rs`, `hydrostatic.rs`); Lamé's cylinder with its orders of convergence (`lame.rs`); the
cells a radius of each degree (`turning.rs`); Kirsch's plate, NAFEMS LE1 and MacNeal–Harder's
problems against their published targets (`benchmarks.rs`); the stress at a hole and a fillet
over six positions of the grid (`hole.rs`, `bracket.rs`); narrow gaps (`gap.rs`, `tray.rs`); the
meshing corpus under its own weight (`corpus.rs`); the iteration (`iteration.rs`).

## Limitations

- Bodies of the open design, one on its own or several held to each other by bonds. Imported
  surface meshes are refused as "not supported yet: …" (with imported surfaces and no open
  design the command is not available); a cell of a partitioned body and a model with contacts,
  ties, couplings, point masses, springs or initial fields are refused.
- Linear elastic, isotropic, static. An orthotropic material and a section that is not solid are
  refused; plastic, hyperelastic and temperature-dependent data are left out with a warning.
- Boundary conditions and loads other than those in the table above are refused by name, as are
  a symmetry or antisymmetry plane inclined to the axes, a frictionless support on a face that is no plane
  normal to X, Y or Z, a force with `distribution` `per_node`, and a load or boundary condition
  that follows an amplitude.
- Sets must name whole geometry faces of the body (for gravity, whole bodies). A set that lists
  nodes, elements, element faces or edges of a mesh, one that names an edge or a vertex of the
  geometry or another body, and a reference point as a target are refused.
- The result is kept on the body's surface only: the stress inside the body is read with `at`.
  The model file does not keep it ([The result kept](#the-result-kept)).
- The accuracy is bounded by the triangulation of curved faces, by the fictitious stiffness and
  by the grid. The stress is the derivative of the cell's polynomial: least accurate on the
  boundary of the body, most of all where a supported face ends, and in a cell that holds
  little material (`fraction` tells how full the cell at a point is).
- `refine` follows the curvature of the surface, not the solution: a stress that peaks at a
  sharp re-entrant edge or where a support ends is refined towards only by the rounds of
  `adapt`, which follow the energy and not the peaks.
- Thin sheet is costly: every cell carries the full degree through the thickness, and cells
  many sheet thicknesses across resolve a plate's bending slowly.
- A factor's memory grows quickly with the degree and the size of the system. The iteration
  takes more steps where a wall is many times thinner than its cells and where cells are
  divided, and saves nothing at degree 1.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/static_grid.rs` | `STATIC_GRID` spec, `run`, `body`, `refuse_interactions`, `material`, `supports`, `loads`, `default_tolerance`, `surface`, `peaks`, `fallbacks` |
| `crates/engine/src/cmd/static_grid/sampled.rs` | the refined triangulation and the values at its points (`refine`, `read`), read by the threads (`each`), the surface drawn (`display`) |
| `crates/engine/src/results.rs` | the result kept (`GridResult`, `GRID_LABELS`), and the refusal of commands that read a mesh (`StepResult::on_mesh`, `Want::Mesh` in `cmd/results.rs`) |
| `crates/engine/src/cmd/forms.rs`, `crates/engine/src/units.rs` | the form `SOLVE_STATIC_GRID`; the units of the reply (`STATIC_GRID`) |
| `crates/ui-egui/src/context.rs`, `pictures.rs`, `reply.rs` | what the form folds under Advanced (`tuning`); the pictures in the help; the summary in the panel (`solve_summary`, `grid_tables`) |
| `crates/fcm/src/solve.rs` | `solve`, `Options`, `Stats`, `Solution`, `Support`, `Load`, the limits |
| `crates/fcm/src/grid.rs`, `reach.rs`, `inside.rs` | the grid, cut cells by exact predicates, inside or outside |
| `crates/fcm/src/refine.rs`, `space.rs`, `legendre.rs` | divided cells, the conforming basis, the shape functions |
| `crates/fcm/src/exact.rs`, `moments.rs`, `cell.rs` | cut cells from their triangles, sum factorisation, cell matrices, Nitsche supports, loads |
| `crates/fcm/src/islands.rs` | the separate pieces of material in a cell, the widths of gaps |
| `crates/fcm/src/condense.rs`, `schwarz.rs`, `iterative.rs` | static condensation, the preconditioner, conjugate gradients and their stop |

## References

- J. Parvizian, A. Düster, E. Rank. *Finite cell method: h- and p-extension for embedded domain problems in solid mechanics.* Comput. Mech. 41(1):121–133, 2007.
- A. Düster, J. Parvizian, Z. Yang, E. Rank. *The finite cell method for three-dimensional problems of solid mechanics.* Comput. Methods Appl. Mech. Engrg. 197(45–48):3768–3782, 2008.
- N. Zander, T. Bog, S. Kollmannsberger, D. Schillinger, E. Rank. *Multi-level hp-adaptivity: high-order mesh adaptivity without the difficulties of constraining hanging nodes.* Comput. Mech. 55(3):499–517, 2015.
- B. Szabó, I. Babuška. *Finite Element Analysis.* Wiley, 1991.
- W. Dörfler. *A convergent adaptive algorithm for Poisson's equation.* SIAM J. Numer. Anal. 33(3):1106–1124, 1996.
- J. Nitsche. *Über ein Variationsprinzip zur Lösung von Dirichlet-Problemen bei Verwendung von Teilräumen, die keinen Randbedingungen unterworfen sind.* Abh. Math. Sem. Univ. Hamburg 36(1):9–15, 1971.
- M. Ruess, D. Schillinger, Y. Bazilevs, V. Varduhn, E. Rank. *Weakly enforced essential boundary conditions for NURBS-embedded and trimmed NURBS geometries on the basis of the finite cell method.* Int. J. Numer. Meth. Engng 95(10):811–846, 2013.
- A. Embar, J. Dolbow, I. Harari. *Imposing Dirichlet boundary conditions with Nitsche's method and spline-based finite elements.* Int. J. Numer. Meth. Engng 83(7):877–898, 2010.
- B. Mirtich. *Fast and accurate computation of polyhedral mass properties.* J. Graphics Tools 1(2):31–50, 1996.
- Y. Sudhakar, J. P. Moitinho de Almeida, W. A. Wall. *An accurate, robust, and easy-to-implement method for integration over arbitrary polyhedra: application to embedded interface methods.* J. Comput. Phys. 273:393–415, 2014.
- A. Hansbo, P. Hansbo. *A finite element method for the simulation of strong and weak discontinuities in solid mechanics.* Comput. Methods Appl. Mech. Engrg. 193(33–35):3523–3540, 2004.
- R. J. Guyan. *Reduction of stiffness and mass matrices.* AIAA J. 3(2):380, 1965.
- E. L. Wilson. *The static condensation algorithm.* Int. J. Numer. Meth. Engng 8(1):198–203, 1974.
- A. Toselli, O. Widlund. *Domain Decomposition Methods: Algorithms and Theory.* Springer, 2005.
- L. F. Pavarino. *Additive Schwarz methods for the p-version finite element method.* Numer. Math. 66:493–515, 1993.
- M. Arioli. *A stopping criterion for the conjugate gradient algorithm in a finite element method framework.* Numer. Math. 97:1–24, 2004.
- Z. Strakoš, P. Tichý. *Error estimation in preconditioned conjugate gradients.* BIT Numer. Math. 45:789–817, 2005.
- J. N. Goodier. *Concentration of stress around spherical and cylindrical inclusions and flaws.* J. Appl. Mech. 1(2):39–44, 1933.
- S. P. Timoshenko, J. N. Goodier. *Theory of Elasticity*, 3rd ed. McGraw-Hill, 1970.
- M.-C. Rivara. *Algorithms for refining triangular grids suitable for adaptive and multigrid techniques.* Int. J. Numer. Meth. Engng 20(4):745–756, 1984.
- M.-C. Rivara, G. Iribarren. *The 4-triangles longest-side partition of triangles and linear refinement algorithms.* Math. Comp. 65(216):1485–1502, 1996.
