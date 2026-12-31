# Mass properties

`model.mass` gives the mass, centre of mass and inertia of the meshed model from its sections and
densities, before anything is solved. It needs a mesh, sections and densities, but no step, no
loads, no elastic constants and no result, and it changes nothing. Compare it with the data sheet, the
design or a scale to find a wrong density, thickness or unit before it reaches a solve.

On the desktop, **Mass Properties** and **Run again** calculate the report in the background.
You can cancel the calculation without changing the model. If you change the default units while
it runs, the report uses the units on display when it opens. **Run again** keeps the original
reference point and expected mass, including the units in which you entered them.

## What it gives

| Key | Meaning |
|---|---|
| `mass`, `volume`, `elements` | the sums over the elements; the mass includes the point masses |
| `center_of_mass` | the centre, `null` when there is no mass |
| `inertia` | the inertia tensor about the centre of mass, `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` |
| `inertia_about` | the same about the point `about`, when one is given |
| `principal_inertia`, `principal_axes` | the principal moments about the centre, smallest first, and the unit vector of each (right-handed; equal moments leave the axes free in their plane) |
| `groups` | the same for each section, geometry body or part instance (`by`); `name` is `null` for elements that mesh no named body or instance |
| `point_masses` | the same for each point mass definition, with the number of nodes it acts on |
| `complete` | whether every element is counted, once, with a density and in the section it was given, and every section and point mass is on all of its set |
| `without_density`, `without_section` | the elements left out: how many, and the labels of the first 100 |
| `stale_sets` | the sets of sections and point masses that list labels of a mesh a remesh replaced: they name other elements now, so the sum is not complete. Define them again, by geometry if they are to follow a remesh |
| `missing_members` | the other sets of sections and point masses that name something not on the mesh (a removed node or element, a body without a mesh): `set`, the sections and point masses on it (`used_by`) and what is `missing` (the first 20). What those would carry is not in the sum |
| `expected` | with `expected` given: the difference, the relative difference and `agrees` |
| `design` | with a design open: its solid bodies beside their meshes |
| `warnings` | what the sums leave out |

**Sign of the products.** The tensor is the J of H = J ω, so its products are tensor components:

Ixx = ∫ (y² + z²) dm and Ixy = −∫ x y dm.

A point mass's `inertia` is given in the same order and sign. Textbooks often define the product as
+∫ x y dm (Meriam & Kraige, app. B): change the sign of such a value before comparing.

**Expected mass.** `"expected": {"mass": 6.2e-4, "tolerance": 0.02}` compares the mass with a value
in the display units; `tolerance` is a fraction of it (0.02 is 2 %). `agrees` is true when the mass
is within it and the model is complete: a sum with something missing agrees with nothing.

**Design.** With a design open, `design` has the volume, mass and centre of its solid bodies from the
CAD geometry, and beside them those of the elements that mesh each body (`mesh_volume`,
`mesh_mass`, `mesh_center_of_mass`), with `volume_difference` and `mass_difference` as fractions of the
design's and the `center_distance`. The design's mass is its volume times the density of the body's elements in
the model (their mean, when the body has several materials), so it checks the mesh and not the
density. Without a density there is a volume to compare and no mass or centre. Of a body meshed with
solids and with shells on its faces or beams along its edges, only the solids are compared: the
elements of the highest dimension. The bodies that are meshed are also summed, and `without_mesh` names the
others (no mesh, or none with a section). `without_section` counts the elements of a body that have no
section: they are not in its `mesh_` values, so a part of the mesh stands beside the whole body, and a
warning names it.

## What is counted

- **Solids** (3D): ρ over the volume the element's own nodes shape, so a mesh of straight edges on
  a round part is a little lighter than the part. The difference falls with h² for linear elements and
  with h⁴ for quadratic ones whose mid-side nodes are on the surface.
- **2D continua**: the section's thickness, centred on the XY plane; axisymmetric elements are the
  full body of revolution about Y.
- **Shells**: ρ t over the mid-surface, which the section's `offset` moves off the nodes, with the
  rotary inertia of the thickness.
- **Beams**: ρ A along the axis with the profile's rotary inertia about the axis, and across it for
  Timoshenko beams. Euler–Bernoulli beams have none across it ([elements](elements.md)).
- **Rods**: ρ A along the line.
- **Point masses**: at every node of their target. A mass with a value per direction counts with
  the mean of the directions the model has.
- Cells of a finite-volume fluid region are not structure and are not counted. Springs, dashpots
  and connectors have no mass.

An element in more than one section is counted once, in the first by name, and the model is not complete.

## Theory

An element of mass matrix M moved by the rigid motion R q, q the three translations and the three
rotations about a point, has the kinetic energy ½ q̇ᵀ (Rᵀ M R) q̇. The 6 × 6 matrix Rᵀ M R holds the
mass, the first moments and the inertia tensor about the point (Cook et al. 2002, ch. 11; Meriam &
Kraige, app. B). The values are therefore those of the mass matrices the solvers use, with the
element's own quadrature. [`solve.frequency`](frequency.md) takes its total mass, centre and inertia,
and [`solve.implicit_dynamic`](implicit-dynamics.md) its total mass, from this calculation, so they
agree to the last digit. With `"mass": "lumped"` they are
those of the lumped matrices, whose mass is at the nodes: the same mass, usually with more inertia.
An offset shell keeps its centre on the mid-surface.

The drilling rotation of a shell, about its normal, has an inertia in the element's mass matrix that
keeps the matrix positive definite. It is not part of the body and is left out.

A 2D continuum's matrix knows its plane only. Across it, a thickness h has ∫ z² dm = m h²/12, and
a body of revolution shares ∫ r² dm equally between X and Z.

## Example

A steel block of 200 × 20 × 20 mm:

```json
[
  {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
  {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex8",
    "corners": [[0,0,0],[200,0,0],[200,20,0],[0,20,0],[0,0,20],[200,0,20],[200,20,20],[0,20,20]],
    "divisions": [10, 2, 2]}},
  {"command": "model.material.create", "params": {"name": "Steel", "density": 7.85e-9}},
  {"command": "model.set.create", "params": {"name": "bar", "geometry": [{"body": "Bar"}]}},
  {"command": "model.section.create", "params": {"name": "Bar", "set": "bar", "material": "Steel", "kind": {"type": "solid"}}},
  {"command": "model.mass", "params": {"expected": {"mass": 6.3e-4, "tolerance": 0.01}}}
]
```

| | Closed form | `model.mass` |
|---|---|---|
| mass | ρ a b c = 6.28 × 10⁻⁴ t | 6.28 × 10⁻⁴ t |
| centre | (100, 10, 10) mm | (100, 10, 10) mm |
| Ixx = m (b² + c²)/12 | 0.0418667 t·mm² | 0.0418667 t·mm² |
| Iyy = Izz = m (a² + c²)/12 | 2.1142667 t·mm² | 2.1142667 t·mm² |

## Limits

- Rods, beams and point masses in axisymmetric models are refused, as the solvers refuse them.
- An element the solvers cannot integrate (turned inside out, without area) is an error that names it.
- A point mass with no node left on the mesh is an error that names it.
- A point `about` so far from the model that the inertia about it is not a finite number is refused.
- The mass is that of the mesh. A hole or a fillet the mesh leaves out is not in it.

## References

- R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element
  Analysis*, 4th ed., Wiley, 2002, ch. 11 (mass matrices).
- J. L. Meriam, L. G. Kraige, *Engineering Mechanics: Dynamics*, Wiley, app. B (mass moments of
  inertia, products of inertia, transfer of axes) and table D/4 (homogeneous solids).
- P. G. Ciarlet, P.-A. Raviart, "Interpolation theory over curved elements, with applications to
  finite element methods", *Computer Methods in Applied Mechanics and Engineering* 1 (1972) 217–249.
