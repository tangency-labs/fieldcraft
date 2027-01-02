# Element library

The finite elements of `crates/fem` that the structural solvers assemble: continuum solids, 2D
continua (plane stress, plane strain, generalized plane strain, axisymmetric), flat and axisymmetric shells, Timoshenko beams, trusses and
the discrete point masses, springs and dashpots. Every element is isoparametric over one shared
shape-function library and declares its nodal and condensed unknowns through one
degree-of-freedom layout, so solids, shells, beams and trusses share nodes in one mesh. A
section assigns the element kind's formulation (integration, incompatible modes, hybrid) to the
elements of a set. The library's scope is modelled on what a full CAE code offers (Abaqus's element
library is the reference for breadth); names, formulations and tests are FieldCraft's own, written
from the published literature, and the deck writers map each element to each solver's name
(`crates/decks`).

| | |
|---|---|
| **Commands** | `model.section.create`, `model.section.edit`; `model.section.compute` (a beam section's properties from its outline); `model.section.outline.create`, `model.section.outline.edit`, `model.section.outline.preview` (a beam section of any shape); `model.mass.create`, `model.spring.create` (discrete elements) |
| **Step procedure** | every structural procedure; which elements each accepts is in [Availability by procedure](#availability-by-procedure) |
| **Solver** | `crates/fem` kernels, assembled by `crates/solver` (implicit, CPU, f64) and `crates/explicit` |
| **Method** | isoparametric displacement elements (Zienkiewicz, Taylor & Zhu 2013; Hughes 2000), incompatible modes (Wilson et al. 1973; Taylor, Beresford & Wilson 1976), mixed u–p (Hughes 2000 §4.3–4.5), MITC shells (Dvorkin & Bathe 1984; Lee & Bathe 2004), the shear-deformable axisymmetric shell frustum (Zienkiewicz, Bauer, Morgan & Oñate 1977), interdependent Timoshenko beam (Friedman & Kosmatka 1993), three-node curved Timoshenko beam with assumed strains (Bathe 2014 §5.4.1; MacNeal 1978; Stolarski & Belytschko 1982), pipes under pressure (Lamé in Timoshenko & Goodier 1970; Sparks 1984), beam section properties from an outline (Green's theorem; Saint-Venant's warping function, Herrmann 1965, Pilkey 2002; Trefftz 1935) |
| **Verified by** | patch tests of every element and formulation, `patch-*`, `mh-solid-patch`, `cantilever-*`, `lame-cylinder*`, `kirsch-plate*`, `mh-thick-cylinder`, NAFEMS LE1–LE7, `scordelis-lo-roof-*`, `pinched-cylinder`, `pinched-hemisphere`, `pipe-closed-pressure`, `pipe-pressure-loop`, `nafems-le7-axisymmetric-shell`, `generalized-plane-strain-tension`, `generalized-plane-strain-bending`, `lame-cylinder-generalized-plane-strain`; `crates/solver/tests/{verification,plane,structural,hybrid,one_d,axishell}.rs` (including `euler_bernoulli_cantilever_deflection_is_exact`, `euler_bernoulli_portal_frame_matches_the_slope_deflection_solution`, `euler_bernoulli_cantilever_frequencies`), `crates/solver/tests/beam3.rs`, `mh-curved-beam3`, `beam3-pinched-ring`, `beam3-timoshenko-frequencies`, `crates/fem/src/basis.rs` tests |

## Synopsis

A solid section with incompatible-mode hexahedra, a hybrid section for rubber, a shell, a
Timoshenko beam and an Euler–Bernoulli beam:

```json
{"command": "model.section.create", "params": {"name": "body", "set": "all", "material": "Steel",
  "kind": {"type": "solid"}, "formulation": {"integration": "full", "incompatible_modes": true}}}
{"command": "model.section.create", "params": {"name": "seal", "set": "rubber", "material": "Rubber",
  "kind": {"type": "solid"}, "formulation": {"hybrid": true}}}
{"command": "model.section.create", "params": {"name": "skin", "set": "panel", "material": "Al",
  "kind": {"type": "shell", "thickness": 2, "offset": 0, "points": 5}}}
{"command": "model.section.create", "params": {"name": "frame", "set": "members", "material": "Steel",
  "kind": {"type": "beam", "profile": {"type": "i", "height": 100, "width": 50, "web": 5, "flange": 8},
           "orientation": [0, 0, 1]}}}
{"command": "model.section.create", "params": {"name": "post", "set": "posts", "material": "Steel",
  "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 20},
           "orientation": [0, 1, 0]},
  "formulation": {"beam_theory": "euler_bernoulli"}}}
```

## Parameters

### Section kind (`kind`)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `type` | `solid` | — | continuum solid elements (tet4, tet10, wedge6, pyramid5, pyramid13, hex8, hex20) |
| `type` | `plane_stress` | — | 2D continuum, σzz = 0; `thickness` required |
| `type` | `plane_strain` | — | 2D continuum, εzz = 0; `thickness` 1 mm by default |
| `type` | `generalized_plane_strain` | — | 2D continuum between bounding planes `thickness` apart (1 mm by default) that may move apart and rotate: εzz = (w + θx (y − y_r) − θy (x − x_r)) / t, with w, θx, θy degrees of freedom 3, 4, 5 of the section's `reference_point` |
| `type` | `axisymmetric` | — | 2D continuum in the half plane x ≥ 0, revolved about Y; forces, reactions and masses are totals over 2π |
| `twist` | `true`, `false` | `false` | axisymmetric sections: a third unknown per node, the hoop displacement u_θ (degree of freedom 3), for torsion |
| `type` | `shell` | — | flat MITC shells (tri3, quad4) |
| `type` | `axisymmetric_shell` | — | two-node shell of revolution about Y (beam2 meridians in the half plane x ≥ 0, nodes on the mid-surface); `thickness` required; forces, reactions and masses are totals over 2π |
| `thickness` | > 0 | — | shell, axisymmetric shell or plane stress/strain thickness |
| `reference_point` (beside `kind`) | a reference point's name | — | generalized plane strain sections only, and required there: the point at (x_r, y_r) whose Z motion and rotations about X and Y are the bounding planes' relative motion |
| `offset` | −0.5 to 0.5 | 0 | shell reference surface offset from the mid-surface, as a fraction of the thickness (0.5: on the side the normal points to) |
| `points` | 1 to 15 | 5 | shell integration points through the thickness |
| `type` | `beam` | — | two-node beam (beam2): Timoshenko, or Euler–Bernoulli by the formulation; three-node beam (beam3), straight or curved: Timoshenko |
| `profile` | `rectangle {width, height}`, `circle {radius}`, `pipe {radius, thickness}`, `i {height, width, web, flange}`, `box {width, height, thickness}`, `general {area, iy, iz, torsion, shear_y, shear_z}` | — | the cross-section; `width` along local y, `height` along local z; a general profile gives the section properties directly in the principal local axes (iy = ∫ z² dA, iz = ∫ y² dA), refused when no section could have them: a shear area above the area, a torsion constant above iy + iz, or iy + iz below A²/2π (a disc's) |
| `orientation` | `[x, y, z]`, nonzero, not along the beam | — | the profile's local y direction, projected normal to each beam's axis (to the tangent at each point of a beam3, which it may not be along anywhere); in a 2D model along Z (`[0, 0, 1]`): the width out of the plane, the height in it |
| `type` | `rod` | — | truss (rod2, rod3) |
| `area` | > 0 | — | truss cross-sectional area |

A 2D model is 2D as a whole: its elements lie in the XY plane, and 2D and solid sections are not
mixed in one model. Trusses and beams join a plane stress or plane strain model: a truss node carries
Ux and Uy, a beam node Ux, Uy and Rz. A model of trusses or beams alone is a 3D model. Axisymmetric shells
join an axisymmetric model without twist, alone or sharing nodes with axisymmetric continua: their nodes carry
Ux (radial), Uy (axial) and Rz.

### Formulation (`formulation`)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `integration` | `full`, `reduced` | `full` | `reduced` exists for hex20 (2 × 2 × 2) and quad8 (2 × 2), and for hex8, 2D plane stress / plane strain quad4, and 3D quad4 shells in explicit dynamics (one point with hourglass control); elsewhere it is refused |
| `incompatible_modes` | `true`, `false` | `false` | enhanced bending modes: hex8 (solid sections) and quad4 (2D sections) only; needs full integration |
| `hybrid` | `true`, `false` | `false` | mixed displacement–pressure: solid, plane strain and axisymmetric sections only; isotropic materials only |
| `beam_theory` | `timoshenko`, `euler_bernoulli` | `timoshenko` | beam sections only; Euler–Bernoulli is the shear-rigid Hermite cubic element without rotary inertia in bending (beam2 only: the check refuses it on beam3) |

### Discrete elements

| Command | Fields | Meaning |
|---|---|---|
| `model.mass.create` | `target` (`{"set"}` or `{"reference_point"}`), `mass` (a number or `[mx, my, mz]`), `inertia` `[I11, I22, I33, I12, I13, I23]` | a point mass at every node of the target, each with the full value; rotary inertia needs rotations (a reference point, or a shell/beam node; explicit dynamics refuses products of inertia) |
| `model.spring.create` | `type` `spring` (`stiffness`) or `dashpot` (`coefficient`); `first`, `second` (optional); `direction` `{"dof": 1..6}`, `{"vector": [x, y, z]}` or `"line"` | without `second` each node of `first` connects to the ground; `dof` 4–6 is torsional; `"line"` acts along the two ends (two-point only) |

## Theory

### Degrees of freedom

Every unknown is a pair (node, `DofKind`):

| `DofKind` | Meaning | Model / deck number |
|---|---|---|
| `Ux`, `Uy`, `Uz` | translations along X, Y, Z | 1, 2, 3 |
| `Rx`, `Ry`, `Rz` | rotations about X, Y, Z | 4, 5, 6 |
| `P` | pressure (mixed u–p elements) | 8 |
| `T` | temperature | 11 |
| `E1`, `E2` | the field unknowns of an edge element's edges and faces (`fieldcraft_fem::nedelec`) | none |

The enum order (Ux, Uy, Uz, Rx, Ry, Rz, T, P, E1, E2) is the numbering order within a slot.
`DofKind::from_number` / `number` convert to the 1-based numbers boundary conditions use
(`number` is `None` for E1 and E2);
`from_direction` / `direction` to the structural directions 0–5.

An element declares its unknowns as `ElementDofs { node: DofSet, internal: Internal }`: the
kinds every node of the element carries (`DofSet::TRANSLATIONS` for solids, `PLANE` for 2D
elements, `PLANE_FRAME` (Ux, Uy, Rz) for the beams of a 2D model, `STRUCTURAL` for shells and beams, `TEMPERATURE` for heat conduction, translations plus
`PRESSURE` for continuous-pressure mixed elements), and the internal unknowns it condenses out
itself (`incompatible_modes`, discontinuous `pressure`), which never reach the global system.
Element matrices are ordered node by node, the node's kinds in `DofKind` order (a shell's
24 × 24 stiffness: node 1 Ux Uy Uz Rx Ry Rz, node 2 …). Solid elements give theirs through
`Formulation::dofs()` / `Solid::dofs()`; trusses declare `fieldcraft_fem::truss::DOFS`
(translations on `Basis::Line2` / `Line3`).

**Numbering** (`DofLayout`). `DofLayout::builder()` collects what every node needs
(`element(labels, dofs)`; `node(label, kinds)` for constraints and boundary conditions that need
a kind no element gives; `edge([a, b], kinds)` and `face([a, b, c], kinds)` for the unknowns of
mesh edges and faces, which edge elements declare; `point(label, kinds)` for reference points),
then `build()`. A node, edge or face carries the union of what was asked for. Unknowns are
numbered mesh nodes in label order, then the edges and the faces that carry unknowns, each in the
order of their sorted labels, then the points in the order added; within a slot its kinds are in
`DofKind` order and its unknowns are contiguous, so a node pair is one dense block in the
assembled matrix, and the same model always gives the same numbering. Lookups: `node(label)` /
`slot(label)` (mesh nodes `0..nodes()`), `edge([a, b])` and `face([a, b, c])` (either order;
`None` for one without unknowns or with a repeated node), `point_slot(k)`, `dof(slot, kind)`,
`range(slot)`, `kinds(slot)`,
`locate(dof) -> (slot, kind)`, `element_dofs(slots, kinds)`, `describe(dof)`, `stride()`
(uniform layouts).

The implicit system (`fieldcraft_solver::system::Mesh::layout`) numbers the mesh nodes, then six
unknowns per coupled reference point. Assembly (`sparse::add_block(k, layout, slots, kinds,
data)`, `add_scalar`, `add_diagonal`) works for any mix of kinds per node, so a solid sharing
nodes with a shell adds its translation block into the shell nodes' six-unknown blocks. Boundary
conditions and loads address (node, kind): a boundary condition holds the kinds a node carries,
and a moment needs rotations. The explicit solver assigns degrees of freedom through `DofLayout`:
three translations (`DofSet::TRANSLATIONS`, with `Uz = 0` held fixed on 2D continuum models where
only `Ux` and `Uy` are active) for solid, 2D continuum (`plane_stress`, `plane_strain`,
`axisymmetric` without twist), and truss nodes, and six structural degrees of freedom
(`DofSet::STRUCTURAL`: three translations plus `Rx, Ry, Rz`, with `Uz = Rx = Ry = 0` clamped in 2D
planar models) for 2-node beam and 3D shell (`tri3`, `quad4`) nodes, so solids, shells, beams, and
trusses can share nodes in one explicit mesh.

### Shape functions

`Basis` is every family's interpolation:

| Family | Reference element | Nodes |
|---|---|---|
| `Line2`, `Line3` | ξ ∈ [−1, 1] | ends −1, 1; line3 adds the middle |
| `Tri3`, `Tri6` | ξ, η ≥ 0, ξ + η ≤ 1 | corners (0,0), (1,0), (0,1); mid-sides of 1-2, 2-3, 3-1 |
| `Quad4`, `Quad8`, `Quad9` | [−1, 1]² | corners counter-clockwise from (−1,−1); mid-sides of 1-2, 2-3, 3-4, 4-1; centre |
| `Tet4`, `Tet10` | unit tetrahedron | corners (0,0,0), (1,0,0), (0,1,0), (0,0,1); mid-sides of 1-2, 2-3, 3-1, 1-4, 2-4, 3-4 |
| `Wedge6`, `Wedge15` | triangle × ζ ∈ [−1, 1] | bottom 1-3, top 4-6; mid-sides of the bottom edges, top edges, vertical edges |
| `Pyramid5` | base [−1, 1]² at ζ = 0, apex (0, 0, 1) | base corners as quad4, then the apex |
| `Hex8`, `Hex20`, `Hex27` | [−1, 1]³ | corners 1-4 at ζ = −1, 5-8 above; hex20 mid-sides (bottom, top, vertical edges); hex27 face centres in `ElementKind::Hex8.faces()` order, then the centre |

Node orders are the model's (`ElementKind::edges()` / `faces()` are the single source): corners,
mid-side nodes in edge order, face nodes, body nodes. tri6 corners are N = L(2L − 1) and its
mid-sides N = 4 Lₐ L_b in area coordinates L₁ = 1 − ξ − η, L₂ = ξ, L₃ = η; quad8 and hex20 are
serendipity, quad9 and hex27 Lagrange. The pyramid's rational functions
N = ¼[(1 − ζ) + ξξᵢ + ηηᵢ + ξᵢηᵢ ξη / (1 − ζ)], N₅ = ζ are linearly complete and conform with
neighbouring tetrahedra and hexahedra (Bedrosian 1992); at the apex the rational term and its
derivatives take their limit along the axis, zero, and quadrature points never lie there. quad9,
hex27 and wedge15 exist as shape functions; no element uses them yet.

`Basis::of(ElementKind)` maps a model element; `nodes()` gives natural node coordinates; `dim()`,
`count()`, `corners()`, `degree()` (the complete polynomial degree reproduced: 1 for the linear
families including the rational pyramid, 2 for the quadratic ones). Evaluation at a natural point
`xi: [f64; 3]` (unused coordinates zero):

- `eval(xi) -> Shape`: values `n` and first derivatives `dn[i] = ∂Nᵢ/∂(ξ, η, ζ)`. tet4, tet10,
  wedge6, hex8 and hex20 use the hand-written functions of `shape.rs` (the solid kernels' path);
  the solid kernel's pyramid5 uses the library's.
- `eval2(xi) -> Shape2`: adds `d2n[i][a][b] = ∂²Nᵢ/∂ξₐ∂ξ_b`, from second-order forward-mode
  automatic differentiation of the same formulas (`jet::Jet`), exact to round-off.
- `gradients(&shape, xyz) -> Gradients`: physical `dx[i] = ∇ₓNᵢ = J⁻¹ ∇_ξNᵢ` and `det J`, with
  J_ab = ∂x_b/∂ξₐ; an inverted or collapsed element is `Error::Degenerate`.
- `hessians(&shape2, xyz) -> Hessians`: physical
  `d2x[i]` = J⁻¹ (H_ξ − Σ_b (∂N/∂x_b) X_b″) J⁻ᵀ with X_b″ = Σᵢ x_{i,b} H_ξ(Nᵢ), the map's second
  derivative (Hughes 2000, §3.9, §4.2), and `laplacian(i)`. Without the X″ term a field linear in
  x would have a nonzero Hessian on a curved element.

A family of dimension d maps onto the first d physical coordinates (plane elements in x–y, lines
along x). Elements embedded in a higher dimension (shells, beams, trusses in 3D) pass node
coordinates in their own local frame.

![Reference solid elements with their natural axes and node numbers](../../media/manual/elements-1.svg)

### Solid continuum elements

The isoparametric displacement formulation (Zienkiewicz, Taylor & Zhu 2013, ch. 6; Hughes 2000,
ch. 3): K = ∫ Bᵀ D B dV and M = ∫ ρ Nᵀ N dV, integrated by Gauss quadrature on the reference
element through the Jacobian of the map. Stress and strain are 6-vectors in the order xx, yy, zz,
xy, xz, yz with engineering shear strains.

| Element | Nodes | Full rule (stiffness) | Reduced | Mass rule | Incompatible modes | Hybrid pressures |
|---|---|---|---|---|---|---|
| tet4 | 4 | centroid (1 point) | — | symmetric 4-point (degree 2) | — | refused |
| tet10 | 10 | symmetric 4-point (degree 2) | — | conical product, 4 per direction (degree 5) | — | 1 (constant) |
| wedge6 | 6 | 3 triangle points × 2 Gauss points | — | the same | — | refused |
| pyramid5 | 5 | collapsed (Duffy) product, 2 × 2 × 2 | — | collapsed product, 3 × 3 × 3 | — | refused |
| pyramid13 | 13 | collapsed (Duffy) product, 3 × 3 × 3 | — | collapsed product, 4 × 4 × 4 | — | refused |
| hex8 | 8 | 2 × 2 × 2 | explicit dynamics only (one point, hourglass control) | 2 × 2 × 2 | 9 condensed modes | 1 (constant) |
| hex20 | 20 | 3 × 3 × 3 | 2 × 2 × 2 | 3 × 3 × 3 | — | 4 (1, x, y, z) |

Pyramid13 uses a rational quadratic serendipity basis with eight midside nodes. Its base has
the quad8 trace used by hex20, and its four sides have the tri6 trace used by tet10.
The reference space is the quadratic serendipity subspace of the pyramidal basis described by
[Bergot, Cohen and Duruflé (2010)](https://doi.org/10.1007/s10915-009-9334-9).

- **Full integration** integrates the stiffness of an undistorted element exactly.
- **Reduced hex20** (2 × 2 × 2) avoids locking at the cost of one spurious mode that a mesh of
  more than one element restrains.
- **Incompatible modes** (hex8): nine internal displacement modes (1 − ξ²), (1 − η²), (1 − ζ²)
  per direction, condensed out of the element (Wilson, Taylor, Doherty & Ghaboussi 1973). Their
  derivatives use the Jacobian at the element centre scaled by det J₀ / det J (Taylor, Beresford
  & Wilson 1976), so the element passes the patch test when distorted. It bends correctly with
  one element through the thickness.
- **Quadrature.** Gauss–Legendre with 1 to 4 points (exact for degree 2n − 1) and its tensor
  products; on the tetrahedron the centroid rule, the symmetric four-point rule and Stroud's
  conical product (the collapsed map ξ = u, η = v(1 − u), ζ = w(1 − u)(1 − v), Jacobian
  (1 − u)²(1 − v), exact for degree 2n − 3 with positive weights; Stroud 1971, §2.7); on the
  wedge the symmetric three-point triangle rule (area coordinates (⅔, ⅙, ⅙) and permutations,
  degree 2) times two-point Gauss in ζ; on the pyramid the collapsed product ξ = u(1 − w),
  η = v(1 − w), ζ = w with weight (1 − w)², which makes the rational functions polynomials.
- **Lumped mass** is the diagonal scaling of Hinton, Rock & Zienkiewicz (1976): the consistent
  diagonal scaled to the element's mass, positive for quadratic elements too.
- **Nodal stresses** extrapolate the integration-point values with the element's linear corner
  functions fitted by least squares (Hinton & Campbell 1974); mid-side nodes take the mean of
  their edge's corners.

**Hybrid (mixed u–p) solids** (`crate::hybrid`). The isotropic elasticity splits as
D = D_dev + K m mᵀ, m = (1, 1, 1, 0, 0, 0), K = mᵀ D m / 9. The mean stress p = N_p · p̂ is an
independent field, discontinuous between elements, enforced weakly (the perturbed Lagrangian of
Hughes 2000, §4.3–4.4):

```text
K_dev = ∫ Bᵀ D_dev B dV,   G = ∫ Bᵀ m N_pᵀ dV,   M = ∫ N_p N_pᵀ dV
[K_dev  G; Gᵀ  −M/K] [u; p̂] = [f; 0]   ⇒   p̂ = K M⁻¹ Gᵀ u,   K_e = K_dev + K G M⁻¹ Gᵀ
```

The condensed stiffness is symmetric positive definite for any ν < ½ with a bounded volumetric
stiffness per element however close ν is to ½, so nothing global changes and Cholesky still
applies; `ElementDofs.internal.pressure` counts the condensed unknowns. Stresses are
D_dev ε + p m with the element's pressure field. With a constant pressure this is the B-bar /
mean dilatation element (Hughes 2000, §4.5; Nagtegaal, Parks & Rice 1974). The pressure spaces
follow the inf-sup analysis (Brezzi & Fortin 1991, ch. VI; Bathe 2014, §4.5): hex20 Q2–P1disc and
tet10 P2–P0 are stable; a single tet10 has three more zero-energy modes that neighbouring elements
restrain; hex8 Q1–P0 passes the patch test and does not lock; it is not inf-sup stable, so some
meshes and constraints show checkerboard element pressures while the displacements stay good;
tet4 and wedge6 lock even with one pressure per element and are refused. A thermal strain splits
the same way: ∫ Bᵀ D_dev ε_th on the nodes and, through the pressure, K G M⁻¹ ∫ N_p tr ε_th, so a
confined heated nearly incompressible solid carries its bulk stress −3KαΔT.

### 2D continuum elements

Plane stress, plane strain and axisymmetric elements (`crate::plane`) lie in the XY plane with
two displacements per node, u along X and v along Y. The strain is (εxx, εyy, εzz, γxy), the
third component out of plane:

- **plane strain**: εzz = 0; σzz = D₃₁εxx + D₃₂εyy + D₃₄γxy is reported;
- **plane stress**: σzz = 0, the elasticity condensed to D̃ᵢⱼ = Dᵢⱼ − Dᵢ₃D₃ⱼ/D₃₃, and
  εzz = −(D₃₁εxx + D₃₂εyy + D₃₄γxy)/D₃₃ is reported;
- **generalized plane strain**: the slice lies between two planes t apart that stay plane but
  move apart and rotate relative to each other, so εzz = (w + θx (y − y_r) − θy (x − x_r)) / t;
  w, θx and θy are degrees of freedom 3, 4 and 5 of the section's reference point at (x_r, y_r);
- **axisymmetric**: x is the radius r, y the axial coordinate, εzz the hoop strain u/r; volumes
  are 2πr dA, so forces, reactions and masses are totals over the circumference.

D is the leading 4 × 4 block of the 3D elasticity, so orthotropic materials with axes along the
global axes work as in solids. Results are reported as the solids' 6-vectors with xz = yz = 0
(axisymmetric: rr, axial, hoop, r-axial). Plane elements integrate over their thickness t.
Rules: tri3 one point, tri6 three points (degree 2), quad4 2 × 2, quad8 3 × 3 or 2 × 2 reduced;
reduced quad4 needs hourglass control and is refused in the implicit solver (explicit dynamics
supports plane-stress, plane-strain, and axisymmetric reduced quad4 with 2D hourglass control). On the axis (r = 0) the hoop strain is
evaluated only at integration points, which lie inside the element for every element with a node
off the axis; the solver holds the radial displacement of nodes on the axis at zero.

**Quad4 incompatible modes** (QM6): the internal modes (1 − ξ²) and (1 − η²) in u and v, mapped
with the centre Jacobian and scaled by det J₀ / det J, condensed out. In an axisymmetric element
the modes also strain the hoop direction, and their strain operator is shifted by its volume mean
(Wilson & Ibrahimbegovic 1990), which leaves the plane case unchanged and makes the axisymmetric
element pass the patch test.

**Hybrid 2D** (plane strain and axisymmetric quad4, quad8 and tri6): one constant pressure per
element, the mean dilatation method (Nagtegaal, Parks & Rice 1974; Hughes 2000, §4.5 for the
axisymmetric B-bar): K = ∫ Bᵀ D_dev B dV + κ g gᵀ / V with g = ∫ Bᵀ m dV, m = (1, 1, 1, 0), the
hoop strain included in the volumetric part. The linear triangle locks and is refused; plane
stress has no volume constraint and is refused.

**Generalized plane strain** (`Theory::GeneralizedPlaneStrain`): a long prismatic body whose ends
are free to extend and bend, where plane strain would hold εzz = 0 and carry whatever axial force
that takes. εzz linear in x and y is the one out-of-plane strain independent of z that is
compatible with in-plane strains independent of z (Saint-Venant's compatibility equations,
Timoshenko & Goodier 1970, §85; the variational form of Li & Lim 2005). With the unit row
r = (1, y − y_r, −(x − x_r)) / t, the element's strain is the plane-strain one plus r·q in its zz
entry, q = (w, θx, θy), so the element gains the coupling ∫ Bᵀ D₍·,zz₎ r dV and the block
∫ D_zz rᵀ r dV over q; its matrices are over the nodes' (u, v) and then q (`Plane::stiffness`,
`Plane::thermal_load`, `Plane::stresses_with_reference`), and incompatible modes
are condensed against both. By virtual work the conjugate forces on q are the axial force
N = ∫ σzz dA, M_x = ∫ σzz (y − y_r) dA and M_y = −∫ σzz (x − x_r) dA: right-handed moments about
X and Y, about the reference point: an axial force on a point off the section's centroid is
eccentric and bends the prism (put the point at the centroid for pure tension). The elasticity is
plane strain's full 4 × 4 block, and holding q = 0 is plane strain
exactly. Loads on the reference point are a force along Z and moments about X and Y (the model
check refuses the other components); its displacement and reaction (w, θx, θy in components 3, 4
and 5) are results. Every element of a section shares its reference point; several sections may
share one or have their own. A uniform εzz is an equilibrium state every element reproduces; a
linear εzz with a linear in-plane field is not (σxx then varies), so the bending state is the
anticlastic quadratic one, which quad8 and tri6 hold exactly. The reference point carries no mass:
in frequency steps the bounding planes' motion has no inertia (the slice's out-of-plane inertia is
left out, as plane strain leaves it out). Hybrid and buckling use are refused.

**In nonlinear steps** (nonlinear geometry on): the bounding planes are fixed in space, and a fibre
runs between them along an arc, so λz = 1 + r(x)·q at the current position x; the element is total
Lagrangian with F = diag(F₂, λz), and N and the moments are taken about the reference point at the
current positions. This is the ring-sector reading of Rivlin's flexure (Rivlin 1949; Ogden 1997,
§5.2.4). Its tangent is symmetric for a hyperelastic material. The materials of the 2D path are accepted (the
hyperelastic laws are the ones verified here), and quad4 incompatible modes are supported; hybrid is refused. The point is a point of space: a force on
it acts where the section now is, so for pure tension hold the section at the point (symmetry planes
through it, or a pin there) or hold Rx and Ry. With nonlinear geometry, pressure and contact on the
section are refused (#1282).

**Axisymmetric with twist** (`crate::twist`): with `"twist": true` each node carries a third
unknown, the hoop displacement u_θ on the model's Z (degree of freedom 3). The element strains are
γ_rθ = ∂u_θ/∂r − u_θ/r and γ_zθ = ∂u_θ/∂z, reported as the components xz and yz, and the twist
stiffness is K_θ = ∫ Bᵀ C B 2πr dA at the element's stiffness points, with C = (G₁₃, G₂₃). It is
uncoupled from the meridian unknowns, whose formulations (reduced, incompatible modes, hybrid) are
unchanged, and u_θ is held at zero on the axis. Loads: hoop forces and tractions may have a Z
component; a moment `[0, T, 0]` on a set is a torque about the axis, spread over the element edges
as Mᵢ = T qᵢ rᵢ / Σⱼ qⱼ rⱼ, with qᵢ = ∫ Nᵢ r 2πr ds (about rᵢ² ds: the weights of τ ∝ r, the forces a rigid rotation of the surface works against) so that Σ = T on any mesh. The sense is right-handed about +Y, as in 3D: the hoop direction is Z, a rotation about +Y carries +X toward −Z, so a torque T gives a z displacement of −κ r z (the hoop displacement of a right-handed twist about +Y) and hoop forces −Mᵢ/rᵢ. A torque on a node on the axis is refused.
Results: u_θ is `displacement[2]`; the Z totals are sums of hoop forces, which balance as torques.
Uniform torsion is reproduced exactly on rectangular quad4 and straight-sided quad8, and to the
integration rule's accuracy on tri6 and reduced quad8; tri3 is second order. Measured on the solid
shaft (r ≤ 2, 2 × 4 → 4 × 8 cells, notes §4): quad4 and quad8 to 10⁻¹⁴ or better, quad8 reduced
1.1·10⁻³ → 2.7·10⁻⁴, tri6 2.0·10⁻⁴ → 5.1·10⁻⁵, tri3 1.6·10⁻¹ → 4.8·10⁻². Sources: Zienkiewicz,
Taylor & Zhu, *The Finite Element Method*, 7th ed., 2013, §6.6; Timoshenko & Goodier 1970, ch. 10.
Twist is for linear static and frequency steps; hoop body forces, nonlinear and buckling steps are
refused.

### Shells

Flat MITC4 quadrilaterals and MITC3 triangles (`crate::shell`) with six unknowns per node. Each
element is built on its mean plane, where membrane, Reissner–Mindlin plate and drilling
stiffness are superposed in local axes and rotated to the global ones (the facet approach;
Zienkiewicz, Taylor & Fox 2014, ch. 9–10). Quadrilaterals on a cylinder whose edges follow the
generators and the circumference are exactly flat.

- **Kinematics.** With z along the element normal, u = u₀ + z θ_y, v = v₀ − z θ_x, w = w₀:
  membrane strains (u₀,x, v₀,y, u₀,y + v₀,x), curvatures (θ_y,x, −θ_x,y, θ_y,y − θ_x,x),
  transverse shear (w,x + θ_y, w,y − θ_x).
- **Section.** Linear elastic and homogeneous through the thickness, integrated in closed form
  (any number of section points gives the same stiffness): with the mid-surface at
  z = e = −offset · t, N = A ε + B κ, M = B ε + D κ with A = Q t, B = Q t e,
  D = Q (t³/12 + t e²), Q the plane stress matrix, and Q_s = k G t γ with k = 5/6.
- **Transverse shear, MITC4.** The covariant shear strains are sampled at the mid-sides
  (ẽ_rt at (0, ±1), ẽ_st at (±1, 0)) and interpolated linearly (Dvorkin & Bathe 1984; Bathe &
  Dvorkin 1985). Membrane and bending use the bilinear fields, all with 2 × 2 Gauss points.
- **Transverse shear, MITC3.** Tied at the mid-sides (½, 0), (0, ½), (½, ½):
  ẽ_rt = e_rt⁽¹⁾ + c s, ẽ_st = e_st⁽²⁾ − c r, c = e_rt⁽³⁾ − e_rt⁽¹⁾ − e_st⁽³⁾ + e_st⁽²⁾, which keeps
  each edge's tangential shear constant (Lee & Bathe 2004). The membrane is the constant-strain
  triangle.
- **Drilling rotation.** Tied to the membrane's in-plane rotation ω = ½ (v,x − u,y) by the
  penalty ∫ γ t (θ_z − ω)² dA (Hughes & Brezzi 1989) with γ = G/100. On the bilinear membrane the
  in-plane rotation of a parallelogram is linear, which θ_z interpolates exactly, so the penalty
  does not lock; scaled with G t, it ties each node's normal rotation to the membrane as the mesh
  is refined. The Scordelis–Lo and pinched-cylinder results change by less than 0.5 % for γ from
  G/1000 to G. On twisted surfaces the penalty adds (t τ)² / (6 (1 − ν) γ/G) to the plate-bending
  compliance at any mesh (τ the twist rate), so a thick twisted shell is soft by that amount.
- **Warped quadrilaterals.** The four nodes lie h, −h, h, −h off the mean plane; each corner of the
  flat element is rigidly tied to its node (u − h θ_y, v + h θ_x), so rigid motions strain nothing
  (MacNeal 1978; Belytschko, Wong & Chiang 1992). Elements warped by more than a tenth of their
  size are refused.
- **Mass.** Consistent: ρ t on the translations, ρ (t³/12 + t e²) on the rotations, ρ t e
  coupling translations and bending rotations when the reference surface is offset; the drilling
  rotation takes the bending rotary inertia, which keeps the mass matrix positive definite.
  Lumped: the diagonal scaled to the element's mass, the rotary inertia isotropic about the node.
- **Stresses.** Section forces and the stresses at the bottom, middle and top of the section at
  the integration points, extrapolated bilinearly to the nodes (quadrilateral) or taken at the
  nodes (triangle). Transverse shear stress is reported at the mid-surface as 3/2 Q/t.

![MITC tying points on the reference quadrilateral and triangle](../../media/manual/elements-2.svg)

### Axisymmetric shells

The two-node frustum (`crate::axishell`): a straight piece of the meridian of a shell of revolution
about Y, in the half plane x ≥ 0 of an axisymmetric model (x the radius r, y the axial coordinate),
nodes on the mid-surface, each with u_r (Ux), u_z (Uy) and the rotation θ about Z (Rz). It is a
beam2 element in an `axisymmetric_shell` section, and shares nodes with axisymmetric continua.

- **Geometry.** Tangent t = (c, s) from node 1 to node 2; normal n = (s, −c), the tangent turned 90°
  clockwise: that side is the top, and a positive pressure pushes against it (toward the left of
  the node order, as on a 2D element's edge and a shell's face).
- **Strains** (Reissner–Mindlin shell of revolution, thin in 1/r): ε_s = c u_r′ + s u_z′,
  ε_θ = u_r/r, κ_s = θ′, κ_θ = c θ/r, γ = s u_r′ − c u_z′ + θ; a fibre at ζ along n strains ε + ζ κ.
- **Section.** Isotropic and homogeneous: N = E t/(1 − ν²) [[1, ν], [ν, 1]] ε,
  M = E t³/(12 (1 − ν²)) [[1, ν], [ν, 1]] κ, Q = k G t γ with k = 5/6.
- **Interpolation and integration.** u_r, u_z and θ linear, the element of Zienkiewicz, Bauer,
  Morgan & Oñate (1977), who integrate it at a single point; here membrane and bending take two
  Gauss points over dA = 2π r ds and only the transverse shear one (the selective form,
  Zienkiewicz, Taylor & Fox 2014), which makes the shear strain constant and frees the
  element from shear locking as in the linear Timoshenko beam (Hughes, Taylor & Kanoknukulchai
  1977). The Gauss points are inside the element, so a pole element (one node on the axis) has
  r > 0 at each; the solver holds the radial displacement of axis nodes, and a smooth cap needs
  its pole held against rotation (a symmetry plane x).
- **Mass.** Consistent: ρ t ∫ Nᵢ Nⱼ dA on u_r and u_z, ρ t³/12 ∫ Nᵢ Nⱼ dA on θ; lumped: the
  diagonal scaled to each total. With free rotations the rotary inertia lets the generators of a
  cylinder tilt (u_r linear, θ uniform) slightly below the ring frequency, by about t²/(2L²).
- **Results.** As a shell's: per node the section forces N_s, N_θ, 0, M_s, M_θ, 0, Q, 0 (per unit
  length; axes meridian, hoop, normal), the Gauss-point values extrapolated linearly and Q the
  one-point value; stresses N/t ± 6M/t² at the top and bottom and the peak shear 3/2 Q/t at the
  middle, in global components with the hoop stress as zz. The top stress joins the nodal average.

### Beams

The two-node Timoshenko beam (`crate::beam`), six unknowns per node, built in local axes and
rotated to the global ones (`crate::frame`, K_g = Tᵀ K_l T). Local x runs from node 1 to node 2;
y is the section's orientation vector made normal to x (the profile's `width` direction);
z = x × y (its `height` direction).

- Axial and torsional stiffness are the exact EA/L and GJ/L. Each bending plane uses the
  interdependent interpolation (cubic deflection, quadratic rotation, coupled through
  Φ = 12 EI / (G A_s L²)), so the shear strain is constant and the element is exact for end loads
  at any number of elements (Przemieniecki 1968, §5.6; Friedman & Kosmatka 1993). Stiffness
  K = ∫ (EI θ′ᵀ θ′ + G A_s (w′ − θ)ᵀ (w′ − θ)) dx and consistent mass
  M = ∫ (ρA N_wᵀ N_w + ρI N_θᵀ N_θ) dx are integrated exactly with four Gauss points; Φ → 0 is
  the Euler–Bernoulli (Hermite) element. The rotation about y is −dw/dx in the x–z plane.
- Euler–Bernoulli (`beam_theory: euler_bernoulli`): the shear-rigid limit Φ = 0 is evaluated exactly,
  with no penalty on the shear term, giving K = EI/L³ [[12, 6L, −12, 6L], [6L, 4L², −6L, 2L²],
  [−12, −6L, 12, −6L], [6L, 2L², −6L, 4L²]] per bending plane (Przemieniecki 1968, §5.6; Cook,
  Malkus, Plesha & Witt 2002, §2.3). The consistent mass is ρAL/420 times [[156, 22L, 54, −13L],
  [22L, 4L², 13L, −3L²], [54, 13L, 156, −22L], [−13L, −3L², −22L, 4L²]] (Przemieniecki 1968, §11;
  Cook et al. 2002, §11.3), with no bending rotary inertia ρI. The lumped mass keeps its rule, so the
  bending rotary diagonal at each node is ρAL³/78.
- Lumped mass: half the mass on each node's translations, half the polar inertia on the twist,
  the consistent bending rotary diagonal scaled like the translations.
- End forces are K u minus the consistent loads of the element's body force: N, V_y, V_z, T,
  M_y, M_z on the cut whose outward normal is +x.
- Section properties: area, I_y = ∫ z² dA, I_z = ∫ y² dA, polar I_y + I_z, torsion constant J and
  shear areas. Rectangle: Saint-Venant's series J = a b³/3 (1 − 192 b/(π⁵ a)
  Σ_{n odd} tanh(nπa/2b)/n⁵), a ≥ b (Timoshenko & Goodier 1970, §109), shear coefficient
  10(1 + ν)/(12 + 11ν). Circle and pipe: J = I_y + I_z, shear coefficients 6(1 + ν)/(7 + 6ν) and,
  for radius ratio m, 6(1 + ν)(1 + m²)² / ((7 + 6ν)(1 + m²)² + (20 + 12ν) m²) (Cowper 1966). I and
  box (thin-walled): J = Σ b t³/3 (open I) and Bredt's 4 A_m² t / p (closed box); shear areas the
  walls parallel to the shear (the web for shear along z, 5/6 of the flanges along y) (Pilkey
  2002, ch. 6).
- **2D models.** A beam in the XY plane of a 2D model keeps the rows and columns Ux, Uy, Rz of these matrices: the
  plane frame element (Przemieniecki 1968, §5.6), axial EA/L and bending with I_y and the shear area along z, the
  profile's `height` in the plane. The orientation is along Z, so Z is a principal axis of the profile and the block
  is uncoupled from Uz, Rx, Ry; any other orientation is refused. Its nodes may be nodes of 2D elements and trusses.
  The planar beam is a Timoshenko beam: an Euler–Bernoulli section and a pipe pressure in a 2D model are refused.
  A moment is about Z; end forces are N, V_z and M_y (V_y, T, M_z zero).

![Beam local axes from the orientation vector](../../media/manual/elements-3.svg)

### Beam section properties from an outline

`model.section.compute` gives the properties of any section drawn as polygons (an outer loop and
holes) in the section's local axes, y along local 1 (the width) and z along local 2 (the height).
It changes nothing in the model; `model.section.outline.create` below makes a beam section of the
same outline.

```json
{"command": "model.section.compute", "params": {"outline": [[0, 0], [20, 0], [20, 60], [0, 60]],
  "holes": [[[2, 2], [18, 2], [18, 58], [2, 58]]], "size": 1}}
```

- **Geometric properties, exact.** Green's theorem turns each area integral into a sum over the
  polygon's edges (Steger 1996; Pilkey 2002, ch. 2): with c = y_i z_{i+1} − y_{i+1} z_i,
  A = ½ Σ c, ∫ y dA = ⅙ Σ (y_i + y_{i+1}) c, ∫ y² dA = 1/12 Σ (y_i² + y_i y_{i+1} + y_{i+1}²) c,
  ∫ y z dA = 1/24 Σ (y_i z_{i+1} + 2 y_i z_i + 2 y_{i+1} z_{i+1} + y_{i+1} z_i) c, the outer loop
  counterclockwise and the holes clockwise. The reply gives the area, the centroid, I_y = ∫ z² dA,
  I_z = ∫ y² dA and I_yz = ∫ y z dA about the centroid (taken with the coordinates shifted to it, so
  a section far from the origin keeps its digits), and the principal axes: the angle θ from local 1
  to axis 1, tan 2θ = −2 I_yz / (I_y − I_z), with I_11 ≥ I_22.
- **Torsion.** Saint-Venant's warping function ω solves ∇²ω = 0 in the section with
  ∂ω/∂n = z n_y − y n_z on every boundary, holes included (Herrmann 1965; Pilkey 2002, ch. 6), in
  the weak form ∫ ∇v · ∇ω dA = ∫ (z ∂v/∂y − y ∂v/∂z) dA, on six-node triangles with straight sides
  over the planar mesher's triangulation. The problem has only Neumann conditions, so ω is fixed up
  to a constant: one node is held at zero, the system solved by sparse Cholesky, and ω shifted to
  ∫ ω dA = 0. J = I_p − ∫ (z ∂ω/∂y − y ∂ω/∂z) dA is evaluated as
  ∫ ((∂ω/∂y − z)² + (∂ω/∂z + y)²) dA, equal at the discrete solution but a sum of squares, so a
  thin open section's J is not a small difference of large numbers. The discrete J is never below
  the exact one (the discrete ω maximises the same functional over fewer functions).
- **Shear centre** by Trefftz's definition (Trefftz 1935): the pole about which the warping
  function ω_s = ω − z_s y + y_s z is orthogonal to y and z. With I_ωy = ∫ y ω dA and
  I_ωz = ∫ z ω dA about the centroid, y_s = (I_yz I_ωy − I_z I_ωz)/D and
  z_s = (I_y I_ωy − I_yz I_ωz)/D, D = I_y I_z − I_yz².
- **Warping constant** I_w = ∫ ω_s² dA, referred to the shear centre with ∫ ω_s dA = 0.
- **Shear areas.** A shear force's stresses come from Saint-Venant's flexure (Timoshenko & Goodier
  1970, ch. 12), on the same mesh and matrix as ω: with the bending gradient p y + q z of a unit
  force, τ = ∇φ₀ + n (∇φ₁ − h), n = ν/(2(1 + ν)), h = (p (y² − z²)/2 + q y z, p y z + q (z² − y²)/2),
  ∫ ∇v · ∇φ₀ dA = ∫ v (p y + q z) dA and ∫ ∇v · ∇φ₁ dA = ∫ ∇v · h dA. Neither function depends on
  the material. The shear area has the same strain energy, 1/A_s = ∫ τ · τ dA (Gruttmann & Wagner
  2001), so A/A_s = c₀ + c₁ n + c₂ n²: `shear_flexibility` gives the three coefficients along local
  1 (`y`), local 2 (`z`) and for their coupling (`yz`). A rectangle has c₀ = 6/5 both ways; a circle
  7/6 + 2n²/3. This is another definition than Cowper's, which the `rectangle`, `circle` and
  `pipe` profiles use, so the same bar typed as a rectangle and as an outline differs slightly
  in its shear stiffness.
- **Convergence.** The section is solved on the mesh of twice `size` and again on that mesh split
  uniformly (each triangle into four), and the finer solution is reported. `convergence` gives the
  change between the two: J relative, I_w and the shear centre absolute (an angle's I_w is nearly
  zero). Rectangles converge at an order of 3.65 to 3.9; the thin-wall formulas are met at the
  second order in t/b.
- Refused by name, with the loop (0 the outline, k hole k) and point: fewer than three points,
  coordinates beyond the model limit, a repeated point or zero-length edge, crossing, touching or
  overlapping edges, a loop with no area, a hole outside the outline or inside another hole; more
  than 100 000 points; a mesh that would exceed `max_elements` (the finer one, default 400 000).
- Not yet: shear stresses over the section, curved boundaries (a circle is
  entered as a polygon, so its numbers are the polygon's), plastic moduli, several materials in one
  section.

### Beam sections of any shape

`model.section.outline.create` makes a beam section from an outline: typed points, a closed
sketch of the open design, or a DXF drawing (`dxf`, its file). The largest loop of a sketch or a drawing is the
outer one, the others holes; arcs, ellipses and splines become straight sides within `chord_tolerance`.

```json
{"command": "model.section.outline.create", "params": {"name": "rail", "set": "rails", "material": "Steel",
  "orientation": [0, 1, 0], "sketch": "Profile"}}
```

- The form draws the section as it is typed or picked: its outline to scale with its size, area, centroid, shear
  centre and principal axes. Nothing is made until OK. `model.section.outline.preview` replies the same to a script.
  The area, the centroid and the axes are exact. The shear centre is solved on a coarse mesh of about 2000 elements,
  so the finished section's may differ a little; an outline of more than 1000 points is previewed without it.
- Edit in the browser opens the same form on the outline kept in the model, measured from its centroid. A section made
  from a sketch or a drawing is edited as its points; choose the sketch or the file again in their place to read a changed one.
- The beams' nodes are at the centroid, wherever the outline is drawn. A sketch's or a drawing's x is local 1, its
  y local 2.
- **DXF.** SolidCraft reads the file, ASCII or binary, blocks included, in the unit the file names (`$INSUNITS`) or in
  millimetres when it names none: check the size the form shows. Text, dimensions, hatches and points are left out and
  listed in `skipped`. Every other curve must be part of a closed loop: a centre line, or a gap between two ends (over
  10⁻⁶ of the section's extent), is refused, with where it is. A closed frame round the section would be taken as its
  outline. So save the section alone, or name its curves with `curves`. A section takes at most 4000 curves, from a
  drawing of at most 5000 in a file of at most 64 MB. The file is read once; the model keeps the outline.
- The outline and its solved properties, but for the warping constant, are kept in the model (an
  `outline` profile). Neither a later change of the design nor a later version of the solver changes
  a saved section; edit it to read the sketch again. Changing its material changes its shear areas with Poisson's ratio.
- **Angles, channels and tees** bend sideways or twist under a load, as the real ones do. The two bending
  planes are coupled by the product of inertia I_yz and the shear flexibility across them, and bending is
  coupled with torsion by the distance from the centroid to the shear centre (`crate::beam::asymmetric`).
  The nodes are at the centroid, and a force on them acts there. A channel carried by its web, or a load on
  a flange, needs the torque of its distance from the centroid as a moment. N, M_y and M_z are given about
  the centroid, T about the shear centre, where it is the torque that twists the beam. **Restrained
  warping is not included** (Pilkey 2002, ch. 7). Where an end is held against warping, the real beam twists
  less than computed, and a normal stress is missing that dies away over √(E I_w/(G J)). It is not small: a
  cantilever 1 m long of a channel with a 100 mm web, 50 mm flanges and 2 mm walls, loaded through its web,
  has 1.19 MPa of it at the flange tips for 10 N, beside 0.75 MPa of bending and
  1.22 MPa (√3 τ) of torsion. The reply's `warnings` say so for a section that any force at its centroid twists and whose warping reaches
  further than its own size: a channel, but not an ordinary angle or tee.
- A section counts as symmetric when I_yz deflects it sideways by less than 10⁻⁶ of its deflection and its shear
  centre is within 10⁻³ of the walls' thickness √(3J/A) from the centroid, along each local axis: room for
  rounded coordinates and for the error of the solved shear centre. The torque left out changes the shear
  stress by at most 0.3 %.
  Its shear along one axis must not shear it along the other either, by more than 10⁻⁴ of the two shear
  flexibilities' mean.
- An asymmetric section is taken by two-node beams in linear steps. Three-node beams, explicit steps, all three
  decks, and 2D models it is not symmetric in refuse it by name.
- Decks: Abaqus (`*BEAM GENERAL SECTION`) and Nastran (`PBEAM`, `PBAR`) carry the properties, not the
  shape. LS-DYNA's resultant beam takes one shear area, so an outline whose two differ
  by more than the solution's error (10⁻⁴) is refused.

### Three-node beams

beam3 (`crate::beam3`) is the quadratic Timoshenko beam, straight or curved, six unknowns per
node, nodes in the order end, end, middle; the middle node may lie off the chord. It sits on the
mid-side nodes of quadratic solid and shell meshes, and follows a curved member with fewer elements
than straight beam2 segments.

- **Geometry.** On ξ ∈ [−1, 1], N = (ξ(ξ − 1)/2, ξ(ξ + 1)/2, 1 − ξ²), the axis x(ξ) = Σ Nᵢ xᵢ,
  ds = J dξ with J = |x′|, the tangent t = x′/J. The section axes at each point are beam2's taken
  along the tangent: e₁ = t, e₂ the orientation vector made normal to t, e₃ = e₁ × e₂. The element
  is refused where x′ vanishes on [−1, 1] (a middle node outside the middle half of a straight
  span folds the axis back; |x′| = |a + bξ| is least at ξ = −a·b/|b|²) and where the orientation
  vector is within a sine of 10⁻⁶ of the tangent anywhere (the least sine of a ratio of two
  quadratics in ξ, found in closed form).
- **Kinematics.** The linearised Reissner beam (Reissner 1973; Simo & Vu-Quoc 1986; for curved
  isoparametric elements Ibrahimbegović 1995): u and θ are interpolated with the same Nᵢ, the
  strains are Γ = ∂u/∂s + t × θ (axial Γ₁, shear Γ₂, Γ₃) and the curvatures κ = ∂θ/∂s (twist κ₁,
  bending κ₂, κ₃), along e₁, e₂, e₃. Rigid motions u = a + ω × x, θ = ω give no strain. Resultants
  N = EA Γ₁, V_y = G A_sy Γ₂, V_z = G A_sz Γ₃, T = GJ κ₁, M_y = EI_y κ₂, M_z = EI_z κ₃, beam2's
  conventions.
- **Locking.** Fully integrated, the quadratic element locks in shear as it gets slender and, when
  curved, in membrane. Γ is replaced by assumed fields linear in ξ, tied to Γ at ξ = ∓1/√3:
  Γ̃(ξ) = Σₖ hₖ(ξ) Γ(ξₖ), hₖ the linear Lagrange functions on those points. This is the mixed
  interpolation of the three-node beam (Bathe 2014 §5.4.1; MacNeal 1978's assumed shear strain),
  applied to the axial strain as well, which removes membrane locking of the curved element
  (Stolarski & Belytschko 1982; Prathap & Bhashyam 1982). On a straight element with its middle
  node midway the tied fields are two-point integration of the Γ terms: the element is exact at its
  end nodes for end loads (θ quadratic, Γ constant, ∫ u′ ds exact at two Gauss points), and its
  stiffness condensed to the ends is beam2's interdependent element (to 10⁻⁹,
  `a_straight_element_condensed_to_its_ends_is_the_two_node_element`).
- **Matrices.** K = ∫ (Γ̃ᵀ C_Γ Γ̃ + κᵀ C_κ κ) ds, C_Γ = diag(EA, G A_sy, G A_sz),
  C_κ = diag(GJ, EI_y, EI_z); consistent mass ∫ ρ (A Nᵢ Nⱼ I + Nᵢ Nⱼ R) ds with the rotary inertia
  R = (I_y + I_z) e₁e₁ᵀ + I_y e₂e₂ᵀ + I_z e₃e₃ᵀ; body force A ∫ Nᵢ b ds; three Gauss points. Lumped
  mass (HRZ, Hinton, Rock & Zienkiewicz 1976): node i takes ∫ Nᵢ² ds / Σⱼ ∫ Nⱼ² ds of the mass on
  its translations and of the rotary inertia tensor ∫ ρ R ds on its rotations, (1/6, 1/6, 2/3) on
  a straight element.
- **Section forces** at the two ends, as beam2's (K u minus the body force's consistent loads), each
  in the section axes at that end; `solve.probe` gives both ends' axes.
- **2D models.** As beam2: the rows and columns Ux, Uy, Rz, the orientation along Z; a planar beam3
  lies in the XY plane and bends in it.
- Not supported on beam3: the Euler–Bernoulli theory and pipe pressures (refused by the model check).

### Pipes under pressure

A pipe is a beam2 whose profile is `pipe` with a bore: outer radius b, wall thickness t, inner radius
a = b − t > 0 (`BeamProfile::bore`). A `pipe_pressure` load acts on a set of such beams:

    {"command": "model.load.create", "params": {"name": "steam", "type": "pipe_pressure", "set": "run", "internal": 10}}

`internal` and `external` are the pressures inside and outside the wall, positive when pressing on it.
Each is uniform along the set's pipes. The load acts in linear static steps only
([Availability by procedure](#availability-by-procedure)).

The wall stresses are Lamé's (Timoshenko & Goodier 1970, §28): σ_r = A − B/r² and σ_θ = A + B/r², with
A = (p_i a² − p_o b²)/(b² − a²) and B = (p_i − p_o) a² b²/(b² − a²). For an internal pressure p alone the bore
hoop stress is p (a² + b²)/(b² − a²). The thin-wall membrane formula p r_m/t, with mean radius r_m, is the
limit of this value, with relative error (t/2r_m)².

Two axial effects act on a closed pipe. First, the wall's Poisson strain: σ_r + σ_θ = 2A at every radius, so
the pressure is a uniform axial strain ε₀ = −2νA/E, applied as an initial strain with the pair −2νA A_w, where
A_w = π (b² − a²). Second, the closed-end force: each end of an element is pulled outwards by
F = p_i A_i − p_o A_o = A A_w, with A_i = π a² and A_o = π b². Between elements in line these forces cancel; at
a closed end the remaining one is the load on the cap; at a bend they add to the resultant of the pressure on
the bend's wall (Sparks 1984 gives the effective-force view). The element's total axial load is therefore
(1 − 2ν) A A_w.

The three cases that follow from this:

- A closed pipe free to stretch stretches by (1 − 2ν) A L/E, with wall force A A_w.
- A pipe held at both ends has no stretch, wall force 2νA A_w, and an effective force of −(1 − 2ν) A A_w,
  which the anchor reacts along the axis.
- A free planar frame of closed pipes of one profile and one material stretches every member by the same
  strain: the frame is similar to its unpressurised self, with no bending. Anchors or mixed profiles make it bend
  (the pipe-pressure-loop case).

The beam's end force N is the wall force, the force on the wall's cut; the closed-end pair is an external load
and is not part of N. The effective force is N − F. The `pipe` result of `solve.probe` gives the radial and
hoop stresses at the bore and at the outside, and the axial stress N/A_w at the two ends
([Output](#output)). Bending, shear and torsion are unchanged: the stiffening of a pressurised pipe against
bending is second order and is not included. The Bourdon effect and the ovalisation of a bend belong to the
elbow, which is not implemented.

Sources: S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., 1970, §28; C. P. Sparks, *The
influence of tension, pressure and weight on pipe and riser deformations and stresses*, J. Energy Resources
Technology 106(1):46–54, 1984.

### Trusses

rod2 and rod3, straight or curved (`crate::truss`; Cook, Malkus, Plesha & Witt 2002, §3.6 and
§6.2; Hughes 2000, §1.10). On ξ ∈ [−1, 1], N = ((1 − ξ)/2, (1 + ξ)/2) for rod2 and
N = (ξ(ξ − 1)/2, ξ(ξ + 1)/2, 1 − ξ²) for rod3 (ends, then the middle). With ds = J dξ,
J = |x′(ξ)| and the tangent t = x′/J, the axial strain is ε = Σᵢ (Nᵢ′/J) t · uᵢ:
K = ∫ E A Bᵀ B ds, consistent mass ρ A ∫ Nᵢ Nⱼ ds per direction, HRZ lumped mass (ρAL/2 at each end
of rod2, ρAL·(1/6, 1/6, 2/3) on a straight rod3), body force A ∫ Nᵢ b ds, and the stress σ = E ε
reported in global axes as the uniaxial tensor σ t tᵀ, so the axial force is N = A tᵀ σ t. Rules:
two Gauss points for rod2, three for rod3. The material is the Young's modulus of an isotropic
material; an orthotropic material is refused. In a 2D model a truss carries the two in-plane
translations.

### Discrete elements

Point masses, rotary inertia, springs and dashpots (`fieldcraft_solver::discrete`) are not mesh
elements: the solver asks the layout for what each needs at its nodes (`discrete::needs`:
translations for a mass or a translational spring, rotations for an inertia or a torsional
spring; a reference point they use gets six) and finds its unknowns with `discrete::dof_of`.

- A point mass adds m_x, m_y, m_z on the node's translations and its inertia tensor (3 × 3,
  products included) on its rotations, the same in the consistent and the lumped mass matrix.
- A spring of stiffness k and unit direction coefficients c on each end's six unknowns adds
  k c cᵀ to each end and −k c cᵀ between them (Cook et al. 2002, §2.2): the elongation is
  cᵀ(u_second − u_first).
- A dashpot has the same form on velocities; static, frequency and buckling steps ignore it with
  a warning; explicit dynamics uses it, and a harmonic step adds it to the damping matrix C.

### Thermal strain

ε_th = α (T − T_ref) along the material axes enters a solid as the load
`Solid::thermal_load(d, &ThermalStrain { alpha, delta })` = ∫ Bᵀ D ε_th dV and its stress as
`Solid::stresses_with(d, u, Some(&thermal))` = D (ε − ε_th), `delta` the nodal T − T_ref. 2D
elements have the same pair (`Plane::thermal_load`, `Plane::stresses_with`): plane stress leaves
εzz free (σzz = 0), plane strain holds it (σzz = −D₃·ε_th), generalized plane strain loads its
reference point too (the thermal axial force and moments, so a free prism expands without
stress), axisymmetric elements strain the hoop direction too. Trusses take the axial part Σ αₖ tₖ² ΔT along their tangent
(`Truss::thermal_load`, `Truss::stresses_with`). Springs, dashpots and point masses have no
thermal strain. Shells and beams take none yet: a static step with temperatures and shells or
beams warns that only solid, 2D and truss elements are strained ([Heat transfer](heat-transfer.md)).

### Availability by procedure

| Element | Linear static, frequency | Buckling | Heat transfer | Nonlinear static | Explicit dynamics |
|---|---|---|---|---|---|
| tet4, tet10, wedge6, pyramid5, pyramid13, hex8 (full, incompatible), hex20 (full, reduced) | yes | yes | yes (conduction on the element's full rule; the formulation does not apply) | yes (hex8 incompatible: enhanced assumed strain, stopped by an hourglass check in large compression) | tet4 (nodal-pressure) and one-point hex8 only |
| hybrid hex8, hex20, tet10 | yes | yes | yes (as the displacement element) | yes (needs the neo-Hookean option or another hyperelastic or plastic model with a volumetric split) | refused |
| plane stress tri3, tri6, quad4, quad8 | yes | yes | refused | refused | tri3 (full integration) and quad4 (one-point reduced integration with hourglass control) |
| plane strain tri3, tri6, quad4, quad8 (and hybrid quad4, quad8, tri6) | yes | yes | refused | yes | tri3 (full integration) and quad4 (one-point reduced integration with hourglass control); hybrid refused |
| axisymmetric tri3, tri6, quad4, quad8 (and hybrid quad4, quad8, tri6) | yes | yes | refused | yes | tri3 (full integration) and quad4 (one-point reduced integration with hourglass control); hybrid refused |
| axisymmetric with twist tri3, tri6, quad4, quad8 | yes | refused | refused | refused | refused |
| generalized plane strain tri3, tri6, quad4 (full, incompatible), quad8 (full, reduced) | yes | refused | refused | yes (pressure and contact refused with nonlinear geometry) | refused |
| shell tri3, quad4 | yes | refused | refused | refused | tri3 (MITC3, full integration) and quad4 (Belytschko–Lin–Tsay one-point reduced integration with hourglass control); isotropic linear elastic |
| axisymmetric shell beam2 | yes | refused | refused | refused | refused |
| beam2, beam3 (also in plane stress and plane strain models) | yes | refused | refused | refused | beam2 (Timoshenko and Euler–Bernoulli, the latter in 3D models only: a 2D model's beam is Timoshenko; isotropic elastic, linear or corotational `SO(3)`); beam3, reduced integration and inelastic beam laws refused |
| rod2, rod3 | yes | refused | refused | refused | rod2; rod3 with `nonlinear_geometry: false` only; elastic only |
| point mass, spring, dashpot | yes (dashpots ignored) | yes (dashpots ignored) | — | springs, along their fixed directions | translational ones, plus diagonal rotary inertia (`I11`, `I22`, `I33`; off-diagonal refused) and rotational springs/dashpots on beam and shell nodes |

A pipe pressure acts in linear static steps; frequency steps ignore loads, and explicit dynamics refuses it.

Explicit dynamics uses its own kernels for the one-point hexahedron and one-point 2D quadrilateral
(uniform strain with Flanagan–Belytschko hourglass control), the constant-strain 2D triangle,
the nodal-pressure tetrahedron, and explicit 3D shells (`ExplicitShell`: Belytschko–Lin–Tsay quad4
with Flanagan–Belytschko hourglass control, warped rigid links, and Hughes–Brezzi drilling, and
MITC3 tri3 with drilling) ([Explicit dynamics](explicit-dynamics.md)). The finite-strain
forms of the solids and 2D elements are described in [Nonlinear static](nonlinear-static.md).

### Decks

The deck writers (`crates/decks`) map each element and formulation to each format's names. The
mappings the element library records: point mass to Abaqus MASS, Nastran CONM1 and LS-DYNA
ELEMENT_MASS (per-direction masses: Nastran only); rotary inertia to ROTARYI, CONM1 and
ELEMENT_INERTIA; springs to SPRING1/2/A, CELAS2 and ELEMENT_DISCRETE (skew fixed directions:
LS-DYNA only); dashpots to DASHPOT1/2/A, CDAMP2 and ELEMENT_DISCRETE; rod2 to T3D2 / T2D2, CROD
and an LS-DYNA truss beam (3D models); rod3 to T3D3 / T2D3 (no Nastran or LS-DYNA counterpart);
beam2 to B31 with the profile's BEAM SECTION (B21 in a 2D model, its first section axis (0, 0, −1)),
CBEAM with its PBEAML (in a 2D model the same cards, the beam grids holding 3, 4, 5), and an LS-DYNA
Belytschko–Schwer resultant beam (ELEMENT_BEAM_ORIENTATION) given the profile's area, second
moments, torsion constant and shear area, the numbers this element uses (isotropic elastic
materials only; I, box and general profiles whose shear areas differ by direction have no LS-DYNA
counterpart, its resultant beams taking one shear area); beams in a 2D model have no LS-DYNA counterpart;
a general profile (its section properties given directly) to B31 with a BEAM GENERAL SECTION and its
TRANSVERSE SHEAR STIFFNESS (B21 in a 2D model, its first section axis (0, 0, −1)), CBEAM with a uniform
PBEAM, and the same resultant beam (its stress and strain output in Abaqus are the section forces SF and
section strains SE, a general section having no section points to give S and E at);
pyramid5 to C3D5, CPYRAM and an LS-DYNA degenerate solid. Pyramid13 is a CPYRAM
with all thirteen grids. Abaqus and LS-DYNA exports report pyramid13
as unsupported. The Euler–Bernoulli beam (`beam_theory`
euler_bernoulli) has no shear flexibility: B33 with the same BEAM SECTION as B31 (with a general
profile its BEAM GENERAL SECTION without TRANSVERSE SHEAR STIFFNESS); CBAR with a PBAR
of A, I1, I2 and J and blank shear factors K1 and K2 (Nastran; PBEAML and PBARL compute shear factors
from the shape, so neither can express it; a general profile's PBAR takes its own properties); no LS-DYNA counterpart is written, its resultant beam
always taking a shear area, so that deck is refused by name. Pipes under a pipe pressure go to Abaqus as PIPE31
with a THICK PIPE beam section and `*DLOAD` PI / PE lines (the pressure and the effective inner or outer
diameter, closed ends); the Nastran and LS-DYNA decks refuse the load by name, since their beams as written here
take no pressure.
Generalized plane strain goes to Abaqus as CPEG3, CPEG6, CPEG4 (4I, 4R) and CPEG8 (8R), with
`*SOLID SECTION, …, REF NODE=` the reference point's node label and the data line's first value
the initial length between the bounding planes (the section's thickness); the reference point's
degrees of freedom 3, 4 and 5 take its loads and conditions. Nastran and LS-DYNA decks refuse it
by name: MSC Nastran has no 2D solid with a reference grid, and Simcenter Nastran's PGPLSN
(CPLSTNi with a control grid) is read only by its SOL 401, which is not written; and
LS-DYNA's 2D forms (plane stress 12, plane strain 13, the axisymmetric solids 14 and 15) have no
reference node.
A planar beam is B21, a Timoshenko beam (the model check refuses an Euler–Bernoulli beam and a pipe pressure in a 2D model).
An axisymmetric shell is SAX1 with a `*SHELL SECTION` of its thickness; its pressure is `*DLOAD` P per element with the
same sign (Abaqus's positive normal of an axisymmetric shell is node 1 → node 2 turned 90° counter-clockwise, and its P
pushes along it). The Nastran deck refuses it: Nastran's conical shell (CCONEAX) belongs to its AXIC model of rings
and harmonics, which takes no GRID and no other element, so it cannot be a section of the deck written here. The
LS-DYNA deck refuses it: LS-DYNA's 2D axisymmetric shell (`*SECTION_BEAM` ELFORM 8) has its cards in the public
manuals and not its formulation, so a deck could not be shown to match this element.
An axisymmetric solid (tri3, quad4, without twist) is LS-DYNA's `*SECTION_SHELL` ELFORM 15, the volume-weighted solid
(Keyword Manual Vol. I R14, `*SECTION_SHELL` Remarks 6 and 11). Its quad4 is written fully integrated, NIP 4 (2 × 2
Gauss, `*SECTION_SHELL` NIP); reduced quad4 is refused, since the public manuals do not state which hourglass control
acts on a 2D solid form in an implicit step. Its nodal loads and edge pressures are written per radian, the model's
totals divided by 2π (`*LOAD_NODE` Remark 3), so the reaction forces LS-DYNA reports come back per radian. Twist,
incompatible modes, hybrid, tri6 and quad8 are refused by name, and so are point masses, springs and dashpots in an
axisymmetric LS-DYNA deck (the model does not define them as ring totals). Nastran still writes no axisymmetric solid.
Plane strain quad4 is LS-DYNA's form 13 fully integrated (NIP 4), its reduced quad4 refused, because no public text names the hourglass control of a 2D solid form in an implicit step; plane
stress (form 12, a shell-class form) keeps one point with the shell stiffness hourglass control (`*HOURGLASS` Remark 10).
beam3 is B32 (B22 in a 2D model) with the same beam sections, its nodes in Abaqus's order (end, middle,
end, as rod3 is written to T3D3); Nastran's CBEAM and LS-DYNA's beams have two nodes, so those decks
refuse it by name.

2D sections with a reference point and shells of revolution, by format:

| Element | Abaqus | Nastran | LS-DYNA |
|---|---|---|---|
| generalized plane strain tri3, tri6, quad4, quad8 | CPEG3, CPEG6, CPEG4 (4I, 4R), CPEG8 (8R), `REF NODE=` | refused: MSC has no 2D solid with a reference grid; Simcenter's PGPLSN is SOL 401 only | refused: no 2D form with a reference node |
| axisymmetric shell beam2 | SAX1, `*DLOAD` P | refused: CCONEAX exists only in the AXIC model (no GRID, no other element) | refused: ELFORM 8's formulation is not published |
| axisymmetric shell beam3 (not in the model yet) | not written: the model has no such element yet | refused as beam2: CCONEAX exists only in the AXIC model | refused: its 2D shell has two nodes |

Sources: MSC Nastran 2022.2 Quick Reference Guide, AXIC Remark 1, CCONEAX Remarks 1 and 2 and PSHLN2 Remark 7, and
MSC Nastran 2022.2 Reference Guide §5.3.3 (the conical shell element); Simcenter Nastran 2512 Quick Reference Guide, PGPLSN, and
Multi-Step Nonlinear User's Guide, "Generalized plane strain (SOL 401)"; LS-DYNA Keyword User's Manual Vol. I (R14), *SECTION_BEAM ELFORM 8 with Remarks 1 and 9,
*ELEMENT_BEAM and *SECTION_SHELL ELFORM 12–15; LS-DYNA Theory Manual (R14), which has no section on beam forms 7 and 8.

## Algorithm

What a solver does with a section's elements:

1. **Resolve.** `system::Mesh::new` reads each section: a solid or 2D section gives its elements
   the material's elasticity matrix D and the formulation from `Formulation::from_section` or
   `plane::formulation`, which refuses a formulation the element kind lacks (by name); a shell or
   beam section builds its `ShellSection` or `BeamSection` (isotropic constants only); a rod
   section takes the Young's modulus.
2. **Number.** The `DofLayout` collects every element's declared kinds and the discrete
   elements' needs; a model above `max_dofs` unknowns stops with
   "the model has N degrees of freedom; the limit is M".
3. **Element matrices.** Stiffness (and mass) are computed in parallel rounds of 4096 elements,
   16 per task, and added in label order, so the sums are those of a sequential loop.
   Incompatible modes and hybrid pressures are condensed inside each element.
4. **Recover.** After the solve, each element evaluates its stresses at its integration points;
   one extrapolation per element type and rule takes them to the nodes.

An element whose Jacobian is not admissible at an integration point is an error naming the
element (`fieldcraft_model::admissible_jacobian`, the same criterion the meshers' gate uses).

## Output

Per element, at the integration points: position, strain and stress (`PointStress`); extrapolated
to the element's nodes (`ElementStress::nodal`); shells: section forces (N, M, Q per length in
the element's axes) and bottom, middle and top stresses; beams: end forces (N, V_y, V_z, T, M_y,
M_z at each end in the section axes there, which differ along a curved beam3) (a pipe under a pipe pressure also its wall stresses: radial and hoop at the bore and the outside, axial at the two ends); trusses: the uniaxial stress tensor. `solve.probe` with `elements`
returns them; [Linear static](linear-static.md#output) describes the nodal averages.

## Worked example

Four steel cantilevers of the same size and mesh density, one per solid formulation, each
clamped at its root and loaded with 1 kN at its tip: hex8 with full integration, hex8 with
incompatible modes, hex20 with full and with reduced integration. Ten elements along a beam of
L/h = 10 show the shear locking of the fully integrated hex8 in bending and how the other
formulations remove it, against Timoshenko beam theory.

| | |
|---|---|
| **Geometry** | four beams 200 mm along x, 20 × 20 mm section, 20 mm apart in y; one block each (`mesh.block`), faces `root` at x = 0 and `tip` at x = 200 |
| **Mesh** | 10 × 2 × 2 elements per beam: `Hex8` hex8 full, `Hex8I` hex8 incompatible modes, `Hex20` hex20 full, `Hex20R` hex20 reduced (2 × 2 × 2) |
| **Material** | E = 210 000 MPa, ν = 0, ρ = 7.85 × 10⁻⁹ t/mm³ (ν = 0 so the clamped root face does not hold a Poisson contraction that beam theory leaves out) |
| **Boundary conditions** | each beam's `root` fixed |
| **Load** | force [0, 0, −1000] N, total, on each beam's `tip` face |
| **Step** | `Bend`, static, all four beams |
| **Units** | mm, t, s, N, MPa |

```json
[
  {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
  {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.0}, "density": 7.85e-9}},
  {"command": "mesh.block", "params": {"body": "Hex8", "kind": "hex8", "corners": [[0, 0, 0], [200, 0, 0], [200, 20, 0], [0, 20, 0], [0, 0, 20], [200, 0, 20], [200, 20, 20], [0, 20, 20]], "divisions": [10, 2, 2], "faces": {"6": "root", "4": "tip"}}},
  {"command": "model.set.create", "params": {"name": "Hex8", "geometry": [{"body": "Hex8"}]}},
  {"command": "model.set.create", "params": {"name": "Hex8-root", "geometry": [{"body": "Hex8", "face": "root"}]}},
  {"command": "model.set.create", "params": {"name": "Hex8-tip", "geometry": [{"body": "Hex8", "face": "tip"}]}},
  {"command": "model.section.create", "params": {"name": "Hex8", "set": "Hex8", "material": "Steel", "kind": {"type": "solid"}}},
  {"command": "model.boundary_condition.create", "params": {"name": "Hex8-clamp", "type": "fixed", "target": {"set": "Hex8-root"}}},
  {"command": "model.load.create", "params": {"name": "Hex8-P", "type": "force", "target": {"set": "Hex8-tip"}, "vector": [0, 0, -1000]}},
  {"command": "mesh.block", "params": {"body": "Hex8I", "kind": "hex8", "corners": [[0, 40, 0], [200, 40, 0], [200, 60, 0], [0, 60, 0], [0, 40, 20], [200, 40, 20], [200, 60, 20], [0, 60, 20]], "divisions": [10, 2, 2], "faces": {"6": "root", "4": "tip"}}},
  {"command": "model.set.create", "params": {"name": "Hex8I", "geometry": [{"body": "Hex8I"}]}},
  {"command": "model.set.create", "params": {"name": "Hex8I-root", "geometry": [{"body": "Hex8I", "face": "root"}]}},
  {"command": "model.set.create", "params": {"name": "Hex8I-tip", "geometry": [{"body": "Hex8I", "face": "tip"}]}},
  {"command": "model.section.create", "params": {"name": "Hex8I", "set": "Hex8I", "material": "Steel", "kind": {"type": "solid"}, "formulation": {"incompatible_modes": true}}},
  {"command": "model.boundary_condition.create", "params": {"name": "Hex8I-clamp", "type": "fixed", "target": {"set": "Hex8I-root"}}},
  {"command": "model.load.create", "params": {"name": "Hex8I-P", "type": "force", "target": {"set": "Hex8I-tip"}, "vector": [0, 0, -1000]}},
  {"command": "mesh.block", "params": {"body": "Hex20", "kind": "hex20", "corners": [[0, 80, 0], [200, 80, 0], [200, 100, 0], [0, 100, 0], [0, 80, 20], [200, 80, 20], [200, 100, 20], [0, 100, 20]], "divisions": [10, 2, 2], "faces": {"6": "root", "4": "tip"}}},
  {"command": "model.set.create", "params": {"name": "Hex20", "geometry": [{"body": "Hex20"}]}},
  {"command": "model.set.create", "params": {"name": "Hex20-root", "geometry": [{"body": "Hex20", "face": "root"}]}},
  {"command": "model.set.create", "params": {"name": "Hex20-tip", "geometry": [{"body": "Hex20", "face": "tip"}]}},
  {"command": "model.section.create", "params": {"name": "Hex20", "set": "Hex20", "material": "Steel", "kind": {"type": "solid"}}},
  {"command": "model.boundary_condition.create", "params": {"name": "Hex20-clamp", "type": "fixed", "target": {"set": "Hex20-root"}}},
  {"command": "model.load.create", "params": {"name": "Hex20-P", "type": "force", "target": {"set": "Hex20-tip"}, "vector": [0, 0, -1000]}},
  {"command": "mesh.block", "params": {"body": "Hex20R", "kind": "hex20", "corners": [[0, 120, 0], [200, 120, 0], [200, 140, 0], [0, 140, 0], [0, 120, 20], [200, 120, 20], [200, 140, 20], [0, 140, 20]], "divisions": [10, 2, 2], "faces": {"6": "root", "4": "tip"}}},
  {"command": "model.set.create", "params": {"name": "Hex20R", "geometry": [{"body": "Hex20R"}]}},
  {"command": "model.set.create", "params": {"name": "Hex20R-root", "geometry": [{"body": "Hex20R", "face": "root"}]}},
  {"command": "model.set.create", "params": {"name": "Hex20R-tip", "geometry": [{"body": "Hex20R", "face": "tip"}]}},
  {"command": "model.section.create", "params": {"name": "Hex20R", "set": "Hex20R", "material": "Steel", "kind": {"type": "solid"}, "formulation": {"integration": "reduced"}}},
  {"command": "model.boundary_condition.create", "params": {"name": "Hex20R-clamp", "type": "fixed", "target": {"set": "Hex20R-root"}}},
  {"command": "model.load.create", "params": {"name": "Hex20R-P", "type": "force", "target": {"set": "Hex20R-tip"}, "vector": [0, 0, -1000]}},
  {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["Hex8-clamp", "Hex8I-clamp", "Hex20-clamp", "Hex20R-clamp"], "loads": ["Hex8-P", "Hex8I-P", "Hex20-P", "Hex20R-P"]}},
  {"command": "solve.static", "params": {"step": "Bend"}},
  {"command": "solve.probe", "params": {"step": "Bend", "at": [[200, 10, 10], [200, 50, 10], [200, 90, 10], [200, 130, 10]]}},
  {"command": "results.reactions", "params": {"step": "Bend", "sets": ["Hex8-root", "Hex8I-root", "Hex20-root", "Hex20R-root"]}},
  {"command": "results.deformed", "params": {"step": "Bend", "show": true, "scale": "auto"}},
  {"command": "results.contour", "params": {"step": "Bend", "field": "displacement_z"}}
]
```

Results from `solve.probe` at the centre of each tip face and the `solve.static` reply (2 520
unknowns, 2 340 free, 218 448 factor entries; under 0.1 s, Apple M4 Max, CPU). The reference is
Timoshenko's deflection δ = F L³/(3 E I) + F L/(κ G A) with I = h⁴/12, G = E/2 (ν = 0), κ = 5/6:
0.952 381 + 0.005 714 = 0.958 095 mm.

| Formulation | Tip u_z (mm) | Reference (mm) | Difference |
|---|---|---|---|
| hex8, full integration | −0.638 095 | −0.958 095 | −33.4 % |
| hex8, incompatible modes | −0.954 762 | −0.958 095 | −0.35 % |
| hex20, full integration | −0.957 770 | −0.958 095 | −0.034 % |
| hex20, reduced integration | −0.957 971 | −0.958 095 | −0.013 % |

| Quantity | FieldCraft | Reference | Difference |
|---|---|---|---|
| Reaction z, each `root` set (`results.reactions`) | 1 000.000 N | 1 000 N | < 10⁻¹⁰ |
| Reaction moment about y, each `root` set | −200 000.000 N·mm | −F L = −200 000 N·mm | < 10⁻¹⁰ |
| `max_von_mises`, all four beams | 150.17 MPa | M/Z = 6 F L / h³ = 150 MPa at the root | +0.12 % |

With ν = 0.3 (G = E/2.6) the same mesh gives −0.661 877, −0.937 099, −0.945 299 and
−0.948 947 mm against 0.959 810 mm (−31.0 %, −2.37 %, −1.51 %, −1.13 %): the fixed root face
then also holds the section's Poisson contraction, which the beam formula leaves out.

![The four cantilevers deformed under their tip loads and coloured by u_z: hex8 full integration in front, then hex8 incompatible modes, hex20 and hex20 reduced](../../media/manual/examples/structural-elements.svg)

**What to look at.** The front beam, fully integrated hex8, deflects a third less than the
others: its trilinear displacement field cannot represent pure bending, and the parasitic
shear strain it carries instead stiffens it (shear locking). The incompatible modes add the
internal (1 − ξ²) modes that let the element bend, and the quadratic hex20 represents the bending
field with its mid-side nodes; with two elements through the depth both come within
0.35 % of beam theory, hex20 within 0.04 %. The reactions and the root moment are exact in all
four: equilibrium does not depend on the formulation.

## Verification

| Case | Reference | Result | Tolerance | Test |
|---|---|---|---|---|
| Patch test, every solid and formulation (tet4, tet10, wedge6, hex8, hex8 incompatible, hex20, hex20 reduced) on a distorted 2 × 2 × 2 patch | theory: linear field exact | displacement error < 10⁻¹², stress < 10⁻¹⁰ | exact | `patch_test_every_element`; `patch-hex8`, `patch-hex8-incompatible`, `patch-hex20`, `patch-hex20-reduced`, `patch-tet4`, `patch-tet10`, `patch-wedge6` (all quantities < 10⁻⁴ %) |
| hex8–pyramid5–tet4 transition patch and uniaxial tension | theory | displacement < 10⁻¹² (patch), < 10⁻¹¹ and stress < 10⁻⁹ (tension) | exact | `hex_pyramid_tet_transition_passes_the_patch_test` |
| MacNeal–Harder solid patch, hex8 incompatible | benchmark (MacNeal & Harder 1985, Table 2(c)) | σ, τ, u at inner node 7: < 10⁻⁴ % | 10⁻⁹ rel. | `mh-solid-patch` |
| 2D patch test, every element and theory | theory | displacement < 10⁻¹⁵, stress < 10⁻¹⁴ | exact | `patch_test_every_element_and_theory` |
| Cantilever tip deflection (Timoshenko, κ = 5/6) | theory | hex20 0.013 %, hex8 incompatible 0.16 %, tet10 0.018 % | 0.5 % | `cantilever-hex20`, `cantilever-hex8-incompatible`, `cantilever-tet10` |
| MacNeal–Harder straight cantilever, one hex8 incompatible through the depth | benchmark | extension −1.24 %; in-plane shear −2.18 %, out-of-plane shear −2.71 %, twist −10.8 % (known failures, MacNeal–Harder's own HEXA(8): 0.981, 0.981, 0.910 of theory) | 2 % | `mh-straight-cantilever` |
| MacNeal–Harder curved cantilever, hex8 | benchmark | −12 % in-plane, −20.2 % out-of-plane (known failures, grades C and D) | 2 % | `mh-curved-cantilever` |
| Nearly incompressible thick cylinder, plane strain, ν = 0.4999 | theory (Lamé) | hybrid hex8 < 1 %, hybrid hex20 < 10⁻⁴, hybrid tet10 < 0.5 %; displacement hex8 below 0.7 of Lamé (locks) | as stated | `nearly_incompressible_thick_cylinder_does_not_lock` |
| MacNeal–Harder thick cylinder, ν = 0.49, 0.499, 0.4999 | benchmark | −1.38 %, −1.40 %, −1.41 % | 2 % | `mh-thick-cylinder` |
| Hybrid block in uniaxial strain; confined heated block | theory | exact (10⁻⁹ displacement, 10⁻⁶ stress); σ = −3KαΔT to 10⁻⁶ | exact | `block_in_uniaxial_strain`, `heated_confined_block_carries_the_bulk_thermal_stress` |
| Shell membrane and bending patch tests (MITC4, MITC3, irregular patch in a tilted plane) | theory | < 10⁻⁹ (moments < 10⁻⁸) | exact | `shell_membrane_patch_test`, `shell_bending_patch_test` |
| Simply supported square plate, deflection and first frequency (Navier) | theory | < 1 % at 16 × 16 cells, quad4 and tri3 | 1 % | `simply_supported_plate_deflection_and_frequency` |
| NAFEMS LE2, LE3, LE6 (MITC4) | benchmark | −0.107 % / −0.161 %, −0.446 %, +2.21 % against the thin-plate target (known failure; −0.037 % against the converged thin-solid value) | 1–2 % | `nafems-le2`, `nafems-le3`, `nafems-le6` |
| Scordelis–Lo roof, pinched cylinder, pinched hemisphere with an 18° hole (MITC4) | benchmark | 1.12 %, 1.15 %, 1.86 % | 2 % | `scordelis-lo-roof-shell`, `pinched-cylinder`, `pinched-hemisphere` |
| Timoshenko cantilever beam, deflection and end forces | theory | < 10⁻⁹ | exact | `cantilever_beam_deflection_is_exact` |
| Portal frame (slope-deflection with Timoshenko members) | theory | sway and base moment < 5·10⁻⁴, joint rotation < 3·10⁻³ | as stated | `portal_frame_matches_the_slope_deflection_solution` |
| Euler–Bernoulli cantilever, deflection in both bending planes, 1 and 4 elements | theory | < 6·10⁻¹⁴ (measured); the omitted shear term would be 14 % | 10⁻⁹ | `euler_bernoulli_cantilever_deflection_is_exact` |
| Euler–Bernoulli portal frame, sway, rotation, lift and base moment, 1 and 3 elements per member (columns' axial flexibility in closed form) | theory | < 7·10⁻¹² (measured) | 10⁻⁹ | `euler_bernoulli_portal_frame_matches_the_slope_deflection_solution` |
| Euler–Bernoulli cantilever frequencies, consistent mass (4th order) and lumped mass (2nd order) | theory | consistent: 0 < error < 1.1 × (β_k L/n)⁴/1440 and order 3.9–4.1 (n = 10 → 20); lumped: order 1.9–2.1 (20 → 40), |error| < 5·10⁻³ | as stated | `euler_bernoulli_cantilever_frequencies` |
| Closed pipe under internal and external pressure, free and held (Lamé; closed-end force) | theory | < 10⁻⁹ | exact | `a_closed_pipe_under_pressure_follows_lame`, `pipe-closed-pressure` |
| Pressurised pipe loop between two anchors (thrust, displacements, wall force) | theory (Castigliano at the elastic centre, Timoshenko members) | < 10⁻⁸ | exact | `a_pressurised_pipe_loop_between_two_anchors`, `pipe-pressure-loop` |
| Planar beams in a 2D model: cantilever (tip shear, tension, moment), one and four elements | theory | < 10⁻⁹; nothing out of plane | exact | `planar_cantilever_beam_is_exact` |
| Planar portal frame on a held plate (slope-deflection); beams stiffening a plane stress plate | theory | sway 1.3·10⁻⁴, joint rotation 1.4·10⁻³, base moment 7·10⁻⁵; 10⁻¹² | as the 3D frame; exact | `planar_portal_frame_matches_the_slope_deflection_solution`, `plane_beams_stiffen_a_plane_stress_plate` |
| NAFEMS FV2 pin-ended double cross, 16 in-plane frequencies, four elements per arm | benchmark; mode 1 also theory (pinned–pinned Timoshenko beam) | −0.51 % to +0.04 % (the targets leave out shear and rotary inertia); mode 1 +3·10⁻⁴ of theory | 1 %; 10⁻³ | `pin_ended_double_cross_in_plane_frequencies`, `nafems-fv2` |
| beam3: straight element condensed to its end nodes, rigid motions of a curved element, one-element cantilever | theory (equals beam2's interdependent element) | < 10⁻⁹; six zero-energy modes exactly | exact | `crates/fem/src/beam3.rs` tests |
| beam3 cantilever, L/h = 2, axial, both shears (a sixth of the deflection), torsion and both bending moments, 1 and 3 elements | theory | < 10⁻⁹ at the nodes | exact | `a_straight_cantilever_is_exact_at_its_nodes` |
| beam3 simply supported beam, L/h = 5, first three frequencies (Euler–Bernoulli 6–44 % higher) | theory (Timoshenko 1921) | consistent mass 2.9·10⁻⁶ to 1.7·10⁻⁴ at 16 elements, from above, order 3.9–4.0; lumped 1.3·10⁻⁶ to 4.4·10⁻⁵; 8 elements 4.5·10⁻⁵ to 2.5·10⁻³ | as stated; 0.5 % | `simply_supported_frequencies_converge_to_timoshenko_beam_theory`, `beam3-timoshenko-frequencies` |
| beam3 quarter-circle cantilever, tip loads in and out of the plane, R/h = 21 and 1000 | theory (Castigliano on the Reissner beam) | 8 elements: −4.6·10⁻⁶ to −8.8·10⁻⁶, the same at both slendernesses (no shear or membrane locking); order 4.0 | 2·10⁻⁵ | `a_quarter_circle_cantilever_converges_without_locking` |
| beam3 pinched ring, quarter with symmetry | theory (Castigliano) | −3.3·10⁻³, −2.1·10⁻⁴, −1.3·10⁻⁵ at 2, 4, 8 elements | 5·10⁻⁴ (4 elements) | `a_pinched_ring_converges_to_castigliano`, `beam3-pinched-ring` |
| MacNeal–Harder curved beam, six beam3 elements | benchmark | in-plane +1.44 %, out-of-plane −0.33 % (the beam's closed form; the targets are the solid ring's) | 2 % | `mh-curved-beam3` |
| beam3 in a 2D model is the in-plane block of the 3D element | theory | < 10⁻¹⁰ | exact | `a_planar_curved_beam_is_the_in_plane_block` |
| Trusses by the method of joints (Pratt, tripod), three-bar truss, rod3 patch, hanging bar | theory | < 10⁻¹⁰ | exact | `crates/solver/tests/one_d.rs` |
| Axisymmetric shell: closed cylinder under internal pressure with its end caps' pull, 1 and 7 elements | theory (membrane) | u_r, σ_θ, σ_z < 10⁻⁹; no bending | exact | `a_closed_cylinder_under_pressure_is_the_membrane_state` |
| Axisymmetric shell: sphere under internal pressure, 16, 32, 64 elements on a quarter meridian | theory (membrane) | u_r −2.3·10⁻³ → −5.9·10⁻⁴ → −1.5·10⁻⁴ (order 2), stresses alike | order > 1.8, 2·10⁻³ | `a_sphere_under_pressure_converges_to_the_membrane_state` |
| Axisymmetric shell: long cylinder (R/t = 1000) under an edge moment and an edge shear, 20 and 40 elements per 1/β | theory (Timoshenko & Woinowsky-Krieger 1959, §114) | edge deflection and rotation ≤ 4.6·10⁻⁴ → ≤ 1.5·10⁻⁴; decay e^(−βx) cos βx to 1.4·10⁻⁴ | 2·10⁻³ | `a_cylinder_edge_load_decays_as_the_bending_boundary_layer` |
| Axisymmetric shell: breathing frequency of a cylinder | theory (ring frequency) | 6·10⁻¹⁶ | 10⁻⁹ | `a_cylinder_breathes_at_the_ring_frequency` |
| NAFEMS LE7 cylinder with a hemispherical cap under pressure, axisymmetric shell, 200 elements per metre | benchmark (NAFEMS thin-shell target 25.86) | σ_yy at D −0.22 % (converged −0.21 %); far-field membrane stresses < 4·10⁻⁶ | 1 % | `nafems-le7-axisymmetric-shell` |
| Kirsch plate, Lamé cylinder, rotating disc and cylinder in 2D | theory | see [Linear static](linear-static.md#verification) | | `crates/solver/tests/plane.rs` |
| Generalized plane strain: free prism under a uniform temperature, every 2D element | theory: free expansion, u = αΔT x, w = αΔT t, no stress | w and u to 10⁻¹², stress < 10⁻⁷ EαΔT (plane strain: σzz = −EαΔT) | exact | `a_free_prism_in_generalized_plane_strain_expands_without_stress`, `generalized_plane_strain_expands_freely_under_a_uniform_temperature` |
| Generalized plane strain: axial force on the reference point at the centroid, every element; off it (eccentric), quad8, tri6, quad4 incompatible | theory: σzz = N/A, w = N t/(E A); eccentric σzz = N/A + N d·(…)/I | < 10⁻¹⁰; eccentric < 10⁻⁹ | exact | `an_axial_force_on_the_reference_point_is_tension_or_eccentric_tension`, `generalized-plane-strain-tension` (oracle) |
| Generalized plane strain: pure bending about X and about Y (beam theory, anticlastic section) | theory (Timoshenko & Goodier 1970, §102) | quad8, quad8 reduced, tri6, quad4 incompatible (2 × 2 to 8 × 4): σzz, in-plane stress and θ = M t/(E I) < 4·10⁻¹⁵; quad4 16 × 8: σzz 1.5·10⁻², θ 2.4·10⁻³; tri3 16 × 8: σzz 1.7·10⁻², θ 7.0·10⁻³ | exact; 2·10⁻² | `a_prism_in_pure_bending_follows_beam_theory`, `generalized-plane-strain-bending` (oracle) |
| Generalized plane strain: Lamé cylinder with free ends and with closed ends (end-cap force on the reference point) | theory (Timoshenko & Goodier 1970, §33) | u_r: quad8 0.002 %, tri6 0.033 %, quad4 incompatible 0.10 %; εz: free < 3·10⁻¹⁴, closed quad8 7.7·10⁻⁶, quad4 incompatible 4·10⁻³ (its straight edges miss the annulus area) | 1 % (u_r) | `lame_thick_cylinder_with_free_and_closed_ends`, `lame-cylinder-generalized-plane-strain` (oracle) |
| Generalized plane strain: patch test (linear in-plane field, prescribed w), every element | theory | stress < 10⁻¹⁷ E | exact | `generalized_plane_strain_patch_test`, `generalized_plane_strain_reproduces_a_linear_out_of_plane_strain` |
| Generalized plane strain with the reference point held is plane strain (static and the first four frequencies); freed, every frequency drops (2–8 % here) | theory | displacements 10⁻¹², frequencies 10⁻⁹ | exact | `a_held_reference_point_is_plane_strain`, `generalized_plane_strain_held_at_its_reference_is_plane_strain` |
| Generalized plane strain, nonlinear: free prism under stretch (neo-Hookean, Mooney–Rivlin, λ = 2 and 1.5), each element | theory: Holzapfel 2000 §6.4–6.5, compressible closed form in uniaxial stress | axial force, σzz, lateral displacement | 10⁻⁶ rel. (oracle); see the solver test | `a_prism_in_generalized_plane_strain_stretches_as_the_closed_form`, `nl-generalized-plane-strain-uniaxial` and `nl-generalized-plane-strain-mooney-rivlin` (oracle) |
| Generalized plane strain, nonlinear: finite bending of a strip into a ring sector, quad8, ny 8 and 16 through the thickness | theory: Rivlin 1949, Ogden 1997 §5.2.4, integrated for the compressible law | moment and axial displacement; Rivlin's closed form at K/μ = 10⁴ | oracle: 10⁻⁵ rel. | `a_strip_in_generalized_plane_strain_bends_as_a_ring_sector`, `nl-generalized-plane-strain-bending` (oracle) |
| Generalized plane strain, nonlinear: the reference point held is plane strain, same iterations and identical displacements and stresses | theory | `==` on displacements and nodal stresses | exact | `a_held_reference_point_is_plane_strain_in_a_nonlinear_step` |
| Solid circular shaft in torsion, axisymmetric with twist (Saint-Venant), quad4 2 × 4 | theory (Timoshenko & Goodier 1970, ch. 10) | u_θ and τ_zθ to the round-off of the solve (τ_rθ −1.4·10⁻¹³ at 80 MPa) | round-off | `shaft-torsion-axisymmetric` (oracle) |
| Hollow circular shaft in torsion, axisymmetric with twist, quad8 2 × 5 | theory (Timoshenko & Goodier 1970, ch. 10) | u_θ and τ_zθ to round-off | round-off | `shaft-torsion-hollow-axisymmetric` (oracle) |
| Torsion of shafts (solid and hollow) and conical shaft, axisymmetric with twist, tri3 to quad8 | theory | solid shaft quad8 u 3.7·10⁻¹⁵; conical shaft quad8 u 6.6·10⁻⁵; tube under hoop traction quad8 2.3·10⁻⁵ → 1.7·10⁻⁶ (quad4 3.2·10⁻³) | as stated | `crates/solver/tests/plane.rs` |
| Torsional frequency, axisymmetric with twist, quad8 | theory | 1.0·10⁻⁶ relative | as stated | `crates/solver/tests/plane.rs` |
| Beam section from an outline: area, centroid, second moments and principal axes of a rectangle, an L, a T and an asymmetric pentagon | theory (composite areas, parallel-axis theorem) | < 10⁻¹² | 10⁻¹² | `polygon_integrals_are_exact`, `section-polygon-integrals` (oracle) |
| Beam section: Saint-Venant's torsion constant of 1 × 1, 2 × 1 and 10 × 1 rectangles | theory (Timoshenko & Goodier 1970, §109) | from above, ≤ 7·10⁻⁶ at 0.5 mm on 10 mm; order 3.65–3.9 | 2·10⁻⁵ | `rectangle_torsion_converges_to_saint_venants_series`, `section-rectangle-torsion` (oracle) |
| Beam section: equilateral triangle, J = √3 a⁴/80, shear centre at the centroid | theory (Timoshenko & Goodier 1970, §110) | J 8·10⁻⁸, shear centre 10⁻⁸ mm | 10⁻⁶ | `equilateral_triangle_torsion`, `section-triangle-torsion` (oracle) |
| Beam section, thin-walled limits as t/b → 0: channel shear centre 3b²t_f/(h t_w + 6 b t_f), I-section I_w = t_f b³ h²/24, equal angle shear centre at the legs' corner and I_w → b³t³/18 | theory (Pilkey 2002; Trahair 1993; Vlasov 1961) | second order in t/b: 6.5·10⁻⁴, 2.5·10⁻⁴, 0.010 t and 1.1·10⁻³ at t/b = 1/40 | 2·10⁻³, 10⁻³, 0.05 mm, 3·10⁻³ | `thin_walled_*`, `section-thin-walled` (oracle) |
| Beam section: a moved and turned section, the same outline on 1 and 8 threads | theory | centres move with it, J and I_w within 10⁻⁴; bit-identical | as stated | `moving_and_turning_a_section_moves_its_centres_only`, `sections_are_deterministic` |
| Asymmetric beam: tip displacements with I_yz, coupled shear and the shear centre off the centroid, all at once | theory (virtual work) | one element exact | 10⁻¹⁰ | `end_loads_are_exact_with_everything_coupled` |
| Asymmetric beam: channel loaded in its web, twist P e L/(G J), e = 3b²/(h + 6b); equal angle out of the load's plane by −I_yz/I_z | theory (Timoshenko 1955, ch. VII; Pilkey 2002, ch. 1) | one element exact | 10⁻¹⁰ | `a_channel_loaded_in_its_web_twists`, `an_angle_bends_out_of_the_loads_plane` |
| Unequal angle, channel and tee from their outlines as cantilevers: tip displacements and twist | theory | as the solved properties | 10⁻³ | `asymmetric_outlines_bend_sideways_and_twist_by_their_closed_forms` |
| Beam section properties computed for a 256-sided tube, entered as a general profile: cantilever tip deflections and twist | theory (Timoshenko & Gere 1972) | within the polygon's 3·10⁻⁴ of the circular tube | 10⁻³ | `computed_section_properties_give_a_cantilever_its_closed_form_deflections` |
| Shape functions, every family | theory | Kronecker delta, partition of unity, monomial reproduction to `degree()` with gradients and Hessians, derivatives against central differences, physical Hessians on affine and curved maps | round-off | `basis::tests`, `dof::tests`, `jet::tests` |

The migration of the solvers to `DofLayout` was checked bit for bit: every result of the solver,
explicit, engine and io test suites hashed identically before and after.

## Limitations

- Shells: tri3 and quad4 only (tri6 and quad8 shells are refused); flat facets (warped quadrilaterals
  tied to their mean plane by rigid links; a twisted thick shell is soft by (t τ)² / (6 (1 − ν) γ/G),
  see Shells); isotropic,
  homogeneous sections; explicit dynamics supports isotropic linear-elastic shells (plasticity,
  damage, erosion, hyperelasticity, orthotropic/composite layups, contact on shell faces, and
  thermal strain are refused or warned as unsupported); buckling uses the initial-stress stiffness
  of the membrane forces only, nonlinear static refuses shells, no heat conduction.
- Beams: beam2 (Timoshenko or Euler–Bernoulli) and beam3 (Timoshenko; no pipe pressure, Abaqus decks only); isotropic material; no warping of open sections; refused in
  buckling, nonlinear and heat transfer steps; no thermal strain.
- Pipes under pressure: uniform pressures per load, closed ends only (an open end takes an opposite nodal force); corners are rigid joints with no elbow flexibility or Bourdon effect; no stiffening of a pressurised pipe against bending (second order); the fluid's mass is not added in frequency steps; Abaqus decks only.
- Trusses: isotropic Young's modulus only; refused in nonlinear steps.
- Reduced integration exists for hex20 and quad8 only in implicit analyses; reduced hex8 and quad4
  need hourglass control and are refused there.
- Hybrid elements need isotropic elasticity; hybrid tet4, wedge6, pyramid5, pyramid13 and tri3 are refused;
  continuous nodal-pressure (Taylor–Hood) elements are not implemented.
- quad9, hex27 and wedge15 have shape functions only.
- Material axes are the global axes: there are no material orientations.
- A 2D model takes no couplings and no shells; its beams have their orientation along Z; a frame of
  beams alone is a 3D model; a pipe pressure is not supported in a 2D model; an axisymmetric model takes no trusses, beams, point masses, springs or dashpots.
- Axisymmetric twist: linear static and frequency steps only; hoop body forces are refused.
  Nastran decks take no axisymmetric section; LS-DYNA decks take those without twist (tri3, fully integrated quad4); the Abaqus deck writes CGAX
  elements and refuses a non-zero prescribed hoop displacement and incompatible modes.
- Generalized plane strain: linear static, frequency and nonlinear static steps; no hybrid or buckling form; with nonlinear geometry, pressure and contact on the section are refused by name (the loaded area follows the out-of-plane stretch, #1282); the reference point has no mass, so its motion has no inertia in frequency steps; Abaqus decks only, and the Abaqus reader does
  not read CPEG elements.
- Axisymmetric shells: two-node, isotropic, homogeneous, mid-surface at the nodes (no offset);
  linear static and frequency steps only; no twist, thermal strain, centrifugal load or heat
  conduction; Abaqus decks only (SAX1).
- Not implemented: elbow elements (ovalisation of pipe bends, von Kármán's flexibility); open-section beams with warping; rebar and stringers;
  three-node axisymmetric shells; quad8 and tri6 shells, continuum
  shells and composite ply layups; membranes and surface elements; a modified quadratic tet;
  cohesive, gasket, infinite, acoustic and rigid elements; heat conduction in 2D, shell and beam
  elements.

## Implementation

| File | Contents |
|---|---|
| `crates/fem/src/dof.rs` | `DofKind`, `DofSet`, `ElementDofs`, `DofLayout` |
| `crates/fem/src/basis.rs`, `jet.rs`, `shape.rs` | `Basis` (every family), second derivatives by forward-mode AD, the hand-written solid functions |
| `crates/fem/src/quadrature.rs` | `Rule`: Gauss–Legendre, tetrahedron, triangle, wedge and pyramid rules |
| `crates/fem/src/element.rs` | `ELEMENT_TYPES`, `Formulation::from_section`, `Solid` (stiffness, mass, lumped mass, body forces, `thermal_load`, `stresses_with`, `geometric_stiffness`), `extrapolation` |
| `crates/fem/src/hybrid.rs` | `pressures`, the deviatoric–volumetric split and the condensation |
| `crates/fem/src/plane.rs` | `plane_type`, `formulation`, `Plane` |
| `crates/fem/src/shell.rs` | `ShellSection`, `Shell` (MITC4, MITC3, drilling, mass, `stresses`), `ExplicitShell` (Belytschko–Lin–Tsay quad4 and MITC3 tri3 explicit shell kernels) |
| `crates/fem/src/axishell.rs` | `AxiShell`: the two-node axisymmetric shell (stiffness, mass, body force, `stresses`) |
| `crates/fem/src/beam.rs`, `frame.rs` | `BeamSection`, `properties`, the beam kernel and `forces`; local frames |
| `crates/fem/src/beam3.rs` | `Beam3`: the three-node beam (assumed strains, mass, HRZ lumping, `forces`) |
| `crates/solver/src/section.rs` | `section::compute`: a beam section's properties from its outline (Green's theorem, the warping function, the shear centre, I_w, the refinement estimate); `model.section.compute` in `crates/engine/src/cmd/define.rs` |
| `crates/fem/src/pipe.rs` | `PipePressure`, `PipeWall` (Lamé), `PipeStress`; `Beam::pressure_load`, `Beam::pipe_stress` in `beam.rs` |
| `crates/fem/src/truss.rs` | `Truss`, `young_modulus`, `DOFS` |
| `crates/solver/src/system.rs` | `Mesh::new` (sections to elements), `Elem::kernel`, `Structural`, `structural_kinds`, `kind_block` |
| `crates/solver/src/discrete.rs` | point masses, springs, dashpots: `needs`, `dof_of` |

## References

- O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu. *The Finite Element Method: Its Basis and Fundamentals*, 7th ed. Butterworth-Heinemann, 2013.
- O. C. Zienkiewicz, R. L. Taylor, D. Fox. *The Finite Element Method for Solid and Structural Mechanics*, 7th ed., 2014.
- T. J. R. Hughes. *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis.* Dover, 2000.
- K.-J. Bathe. *Finite Element Procedures*, 2nd ed., 2014.
- R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt. *Concepts and Applications of Finite Element Analysis*, 4th ed. Wiley, 2002.
- E. L. Wilson, R. L. Taylor, W. P. Doherty, J. Ghaboussi. *Incompatible displacement models.* In Numerical and Computer Methods in Structural Mechanics, Academic Press, 43–57, 1973.
- R. L. Taylor, P. J. Beresford, E. L. Wilson. *A non-conforming element for stress analysis.* IJNME 10(6):1211–1219, 1976.
- E. L. Wilson, A. Ibrahimbegovic. *Use of incompatible displacement modes for the calculation of element stiffnesses or stresses.* Finite Elements in Analysis and Design 7(3):229–241, 1990.
- J. C. Nagtegaal, D. M. Parks, J. R. Rice. *On numerically accurate finite element solutions in the fully plastic range.* CMAME 4(2):153–177, 1974.
- F. Brezzi, M. Fortin. *Mixed and Hybrid Finite Element Methods.* Springer, 1991.
- L. Bedrosian. *Shape functions and integration formulas for three-dimensional finite element analysis.* IJNME 35(1):95–108, 1992.
- A. H. Stroud. *Approximate Calculation of Multiple Integrals.* Prentice-Hall, 1971.
- E. Hinton, T. Rock, O. C. Zienkiewicz. *A note on mass lumping and related processes in the finite element method.* Earthquake Eng. Struct. Dyn. 4(3):245–249, 1976.
- W. D. Pilkey. *Analysis and Design of Elastic Beams: Computational Methods.* Wiley, 2002.
- L. R. Herrmann. *Elastic torsional analysis of irregular shapes.* J. Eng. Mech. Div. ASCE 91(EM6):11–19, 1965.
- E. Trefftz. *Über den Schubmittelpunkt in einem durch eine Einzellast gebogenen Balken.* ZAMM 15:220–225, 1935.
- C. Steger. *On the calculation of arbitrary moments of polygons.* Technical Report FGBV-96-05, Technische Universität München, 1996.
- V. Z. Vlasov. *Thin-Walled Elastic Beams*, 2nd ed. Israel Program for Scientific Translations, 1961.
- N. S. Trahair. *Flexural-Torsional Buckling of Structures.* E & FN Spon, 1993.
- E. Hinton, J. S. Campbell. *Local and global smoothing of discontinuous finite element functions using a least squares method.* IJNME 8(3):461–480, 1974.
- E. N. Dvorkin, K.-J. Bathe. *A continuum mechanics based four-node shell element for general nonlinear analysis.* Engineering Computations 1(1):77–88, 1984.
- K.-J. Bathe, E. N. Dvorkin. *A four-node plate bending element based on Mindlin/Reissner plate theory and a mixed interpolation.* IJNME 21(2):367–383, 1985.
- P.-S. Lee, K.-J. Bathe. *Development of MITC isotropic triangular shell finite elements.* Computers & Structures 82(11–13):945–962, 2004.
- T. J. R. Hughes, F. Brezzi. *On drilling degrees of freedom.* CMAME 72(1):105–121, 1989.
- J. S. Przemieniecki. *Theory of Matrix Structural Analysis.* McGraw-Hill, 1968.
- O. C. Zienkiewicz, J. Bauer, K. Morgan, E. Oñate. *A simple and efficient element for axisymmetric shells.* IJNME 11(10):1545–1558, 1977.
- T. J. R. Hughes, R. L. Taylor, W. Kanoknukulchai. *A simple and efficient finite element for plate bending.* IJNME 11(10):1529–1543, 1977.
- S. Timoshenko, S. Woinowsky-Krieger. *Theory of Plates and Shells*, 2nd ed. McGraw-Hill, 1959.
- Z. Friedman, J. B. Kosmatka. *An improved two-node Timoshenko beam finite element.* Computers & Structures 47(3):473–481, 1993.
- E. Reissner. *On one-dimensional large-displacement finite-strain beam theory.* Studies in Applied Mathematics 52(2):87–95, 1973.
- J. C. Simo, L. Vu-Quoc. *A three-dimensional finite-strain rod model. Part II: computational aspects.* CMAME 58(1):79–116, 1986.
- A. Ibrahimbegović. *On finite element implementation of geometrically nonlinear Reissner's beam theory: three-dimensional curved beam elements.* CMAME 122(1–2):11–26, 1995.
- R. H. MacNeal. *A simple quadrilateral shell element.* Computers & Structures 8(2):175–183, 1978.
- H. Stolarski, T. Belytschko. *Membrane locking and reduced integration for curved elements.* J. Appl. Mech. 49(1):172–176, 1982.
- G. Prathap, G. R. Bhashyam. *Reduced integration and the shear-flexible beam element.* IJNME 18(2):195–210, 1982.
- S. P. Timoshenko. *On the correction for shear of the differential equation for transverse vibrations of prismatic bars.* Philosophical Magazine 41(245):744–746, 1921.
- G. R. Cowper. *The shear coefficient in Timoshenko's beam theory.* J. Appl. Mech. 33(2):335–340, 1966.
- S. P. Timoshenko, J. N. Goodier. *Theory of Elasticity*, 3rd ed. McGraw-Hill, 1970.
- S. Li, S.-H. Lim. *Variational principles for generalized plane strain problems and their applications.* Composites Part A 36(3):353–365, 2005.
- R. S. Rivlin. *Large elastic deformations of isotropic materials V: the problem of flexure.* Proc. R. Soc. A 195:463–473, 1949.
- R. W. Ogden. *Non-linear Elastic Deformations.* Dover, 1997, §5.2.4.
- C. P. Sparks. *The influence of tension, pressure and weight on pipe and riser deformations and stresses.* J. Energy Resources Technology 106(1):46–54, 1984.
- W. D. Pilkey. *Analysis and Design of Elastic Beams.* Wiley, 2002.
- R. H. MacNeal, R. L. Harder. *A proposed standard set of problems to test finite element accuracy.* Finite Elements in Analysis and Design 1(1):3–20, 1985.
- D. P. Flanagan, T. Belytschko. *A uniform strain hexahedron and quadrilateral with orthogonal hourglass control.* IJNME 17(5):679–706, 1981. doi:[10.1002/nme.1620170504](https://doi.org/10.1002/nme.1620170504)
