# Creeping flow

`solve.creeping_flow` finds the steady flow of a fluid so viscous that its inertia does not count: a
polymer melt in a 3D printer's nozzle, an extrusion die or a mould's runner, grease in a gap, honey.
Such a flow is out of reach of the [lattice](lattice-boltzmann.md), whose time step shrinks as the
viscosity grows.

| | |
|---|---|
| **Commands** | `solve.creeping_flow` |
| **Step procedure** | none: it takes the mesh and a material, and has no stored result; `draw` shows the flow |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Taylor–Hood finite elements (quadratic velocity, linear pressure), linear temperatures with SUPG upwinding; Picard then Newton iterations on the viscosity; sparse symmetric LDLᵀ. Elastic melts by the logarithm of the conformation, with SUPG and DEVSS |
| **Verified by** | `crates/solver/tests/creeping.rs`: Newtonian slits at any angle, power-law and Carreau pipes, a dragged film, a closed box under a lid; a film that heats itself (Nahme), the heat of a pipe (Graetz), layered walls and a steel pipe that conduct the heat away, the heat's balance; elastic melts in a film, a slit, a pipe and round a cylinder |

## Synopsis

Mesh the **fluid** (the die round it only to conduct heat, below) with quadratic elements, and name its openings. Half of a slit
30 mm long, 2 mm high and 10 mm wide, with 20 mm³/s through it:

```json
[
  {"command": "mesh.block", "params": {"body": "Slit", "kind": "hex20", "divisions": [2, 2, 1],
    "corners": [[0, 0, 0], [30, 0, 0], [30, 2, 0], [0, 2, 0],
                [0, 0, 10], [30, 0, 10], [30, 2, 10], [0, 2, 10]],
    "faces": {"1": "left", "2": "right", "3": "middle", "4": "out", "6": "in"}}},
  {"command": "model.set.create", "params": {"name": "In", "geometry": [{"body": "Slit", "face": "in"}]}},
  {"command": "model.set.create", "params": {"name": "Out", "geometry": [{"body": "Slit", "face": "out"}]}},
  {"command": "model.set.create", "params": {"name": "Middle", "geometry": [{"body": "Slit", "face": "middle"}]}},
  {"command": "model.set.create", "params": {"name": "Left", "geometry": [{"body": "Slit", "face": "left"}]}},
  {"command": "model.set.create", "params": {"name": "Right", "geometry": [{"body": "Slit", "face": "right"}]}},
  {"command": "model.material.create", "params": {"name": "Melt", "density": "1000 kg/m³",
    "fluid": {"type": "newtonian", "viscosity": "800 Pa·s"}}},
  {"command": "solve.creeping_flow", "params": {"material": "Melt",
    "openings": [{"set": "In", "flow_rate": "20 mm³/s"}, {"set": "Out", "pressure": 0}],
    "symmetry": ["Middle", "Left", "Right"]}}
]
```

The pressure at the inlet is 3μLQ/(Wh³) = 0.018 MPa.

**With heat**, say where the fluid's temperature is known instead of giving it one everywhere. The
material then needs a conductivity and a specific heat (`Wall` is a set of the slit's upper face):

```json
{"command": "solve.creeping_flow", "params": {"material": "Melt",
  "openings": [{"set": "In", "flow_rate": "20 mm³/s"}, {"set": "Out", "pressure": 0}],
  "symmetry": ["Middle", "Left", "Right"],
  "temperatures": [{"set": "In", "temperature": "220 °C"},
                   {"set": "Wall", "temperature": "200 °C", "film": "500 W/(m²·K)"}]}}
```

**With the metal round it**, mesh the nozzle or the die together with the fluid, so that they share their
nodes where they touch, and give the temperatures on the outside of the two. The sets of `symmetry` and
`openings` stay on the fluid's free faces, never where it meets the metal:

```json
{"command": "solve.creeping_flow", "params": {"material": "Melt",
  "openings": [{"set": "In", "flow_rate": "20 mm³/s"}, {"set": "Out", "pressure": 0}],
  "symmetry": ["Middle", "Left", "Right"],
  "solids": [{"set": "Nozzle", "material": "Brass"}],
  "temperatures": [{"set": "In", "temperature": "220 °C"},
                   {"set": "Heater", "temperature": "230 °C"},
                   {"set": "Tip", "temperature": "25 °C", "film": "20 W/(m²·K)"}]}}
```

**An elastic melt** has a `polymer` in its material, one mode or several (below). The drag on a body at
rest is the `force` on a set with no velocity:

```json
[
  {"command": "model.material.create", "params": {"name": "Melt", "density": "1000 kg/m³",
    "fluid": {"type": "newtonian", "viscosity": "100 Pa·s"},
    "polymer": [{"viscosity": "2000 Pa·s", "relaxation_time": "20 ms", "mobility": 0.2},
                {"viscosity": "800 Pa·s", "relaxation_time": "2 ms", "mobility": 0.2}]}},
  {"command": "solve.creeping_flow", "params": {"material": "Melt",
    "openings": [{"set": "In", "flow_rate": "20 mm³/s"}, {"set": "Out", "pressure": 0}],
    "velocities": [{"set": "Pin", "velocity": [0, 0, 0]}],
    "symmetry": ["Middle", "Left", "Right"]}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `material` | a material with a `fluid` | — | its viscosity: Newtonian, power law, Carreau–Yasuda, Cross or Cross-WLF |
| `temperature` | above absolute zero | none | the fluid's temperature, the same everywhere; Cross-WLF needs it unless `temperatures` are given |
| `temperatures` | rows of `set`, `temperature` and `film` | none | faces held at a temperature, or with `film`, a heat transfer coefficient, passing heat to what is at that temperature behind them. With any, the flow has heat; not with `temperature` |
| `solids` | rows of `set`, a set of elements, and `material` | none | solids at rest that conduct the flow's heat; their materials need a conductivity. Only with `temperatures` |
| `openings` | rows of `set` and `pressure` or `flow_rate` | none | where the fluid comes in and goes out; a flow rate is positive in and negative out |
| `velocities` | rows of `set`, `velocity` | none | moving walls, and inlets with a given velocity |
| `symmetry` | sets of faces | none | flat faces that nothing crosses and nothing drags at; a set with a `velocity` that meets one moves along it |
| `set` | a set of elements | every solid element not in `solids` | the fluid |
| `nodes` | up to 1000 labels | none | nodes whose velocity and pressure the reply gives, and with heat the temperature; a solid's have that alone |
| `draw` | true or false | false | show the flow on the mesh (below) |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

The elements are `tet10` or `hex20`; or, in an axisymmetric model (its solids may be axisymmetric too), the `tri6` or `quad8` of an
**axisymmetric section**, x the radius and y the axis, whose boundaries are sets of element edges. The
axis needs no set. Flow rates and powers are those of the whole ring.

**Every face in none of the sets is a wall** that the fluid sticks to. A face has one condition. A node
that a wall shares with an opening or a moving set is the wall's.

An **opening** is flat, and the fluid crosses it at right angles, as it would in a long channel that
goes on from it: put it a gap's height or so away from a corner or a change of section. At least one
opening has a pressure, which the others' are measured from. A flow with no opening, driven by a moving
wall alone, has its pressures measured from their mean.

A face with none of the `temperatures` is **insulated**. Give one where the fluid comes in: without it,
the fluid is taken to come in as hot as what it meets there, as in a flow long since settled, and the
reply warns of it. An outlet needs none. Where two sets with a temperature meet, the first listed has the
nodes they share, unless the earlier one is a film row: a film row adds heat transfer but holds no
temperature, so a fixed-temperature row listed after it holds their shared nodes.

The **solids** have elements of the same kinds as the fluid. The fluid sticks to a face it shares with one,
which can be in none of the other sets. Every face on the outside of a solid with no temperature is
insulated. A set whose faces are partly the fluid's and partly a solid's, such as the whole inlet end of a
nozzle, holds both at its temperature.

The reply gives each opening's `pressure` and `flow_rate`, the `force` of the fluid on each of
`velocities` (in an axisymmetric section along the axis alone), the `max_velocity`, the range of the
`pressure`, the largest `shear_rate` and the range of the `viscosity` at the integration points (0 for
a fluid at rest whose law has none there), the `power` the flow turns into heat, the fluid's `volume` and the `reynolds` number. With heat it also gives
the range of the `temperature`, the mean `temperature` of what passes each opening, by volume, and the
`heat` conducted into the fluid and its solids through each set of `temperatures`, negative where they are
cooled, and the range of the `temperature` in each of the `solids`.

With a polymer it gives the `weissenberg` number, the longest relaxation time times the root mean square
shear rate, and the largest tension in the polymer, `max_tension`, its greatest principal stress at a
node. Each of `nodes` has its `polymer_stress` (xx, yy, zz, xy, xz, yz; in an axisymmetric section zz is
the hoop's). The `viscosity` is that of the whole at rest, and the `power` that which the viscous and the
elastic stress take together. `draw` shows the tension too.

With `draw` the app shows the flow on the mesh, contoured by its speed. The velocity, the pressure and,
with heat, the temperature are kept as results that come with their own grid, as an imported VTU's are:
they take the place of any imported before, are saved with the project, and are chosen with
`results.external.view` by the names the reply lists in `drawn`, which give their units. They stay as they
were solved when the model changes. In a solid the velocity is zero. The pressure is the fluid's where a solid node meets the fluid, so a
solid's contour shows that pressure near the interface, and zero only at solid nodes away from it.

## Theory

```text
∇·(2μ(γ̇) D) − ∇p = 0,   ∇·u = 0,   D = ½(∇u + ∇uᵀ),   γ̇ = √(2 D:D)
```

The velocity is quadratic and the pressure linear on each element (Taylor and Hood 1973), a pair
whose pressures do not oscillate.

**Viscosity.** The first iterations take the viscosity at the last velocity (Picard), which closes in
from anywhere only where the error left each time, a share |1 − n| for a power law of index n, is
below one: for indices from 0 to 2. So where the viscosity rises with the shear rate its slope counts from
the start, as in Newton's iterations: the stress is then convex in the rate, and they close in from above
for any index. Once the forces balance to a tenth, Newton's iterations take over and square the error.
A Newton step that makes the balance worse is dropped. The solve ends when the forces left over are below 1e-8 of the largest
viscous force, and the divergence below 1e-8 of the largest shear; it is refused if 200 iterations do
not get there. Below a millionth of the flow's root mean square shear rate the viscosity is held, so a
power law's stays finite on a centreline.

**Pressure.** Each iteration adds a small multiple of the pressures' own mass matrix, acting on their
increment alone. It makes the matrix safe to factor in any order, and leaves nothing behind in the
converged flow, whose divergence is zero against every linear pressure.

**Heat.**

```text
ρc u·∇T = ∇·(k∇T) + μγ̇²
```

The temperature is linear on each element, like the pressure, and the viscosity at every point is that
of the temperature there: Cross-WLF's, or a Newtonian fluid's temperature table. The conductivity and the
specific heat follow their tables too; the density is the constant one, for the flow keeps its volume.
Melts conduct so badly that the flow outruns conduction in any element, so the equations lean upwind
along the flow, with the parameter that makes a uniform flow exact at the nodes (Brooks and Hughes 1982).
The upwinding tests the whole equation, the conduction's change with a conductivity table included.
It adds no smearing across the flow, and vanishes as the mesh is refined. Because the temperature is one
of the functions the divergence is zero against, the heat balances as a whole: what the flow carries out
is what it makes and what is conducted in. With a table of the specific heat the heat carried is no longer
linear in the temperature, and the balance closes only as the mesh is refined.

In a solid nothing moves and nothing is made, so 0 = ∇·(k∇T) with its own conductivity. The corners it
shares with the fluid have one temperature, and the heat that leaves the one enters the other.

Every iteration solves the flow at the last temperatures and then the temperatures at that flow, until
the forces balance as above and the heat to 1e-10 of what is carried, conducted and made. A melt driven by
a **pressure** may have no steady flow: the heat it makes thins it, it runs faster and makes more. The
iterations then run out; give the flow rate instead, whose heating falls as the melt thins.

### Elastic melts

A melt's chains remember how they were stretched for a time λ, and pull along the flow while they do.
Each mode of the material's `polymer` has a conformation tensor c, the identity at rest, and a stress
τ = (η/λ)(c − I) that adds to the solvent's 2η_s D:

```text
λ(∂c/∂t + u·∇c − (∇u)ᵀ·c − c·∇u) = −Y(c − I) − α(c − I)²,   Y = 1 + ε tr(c − I)  or  exp(ε tr(c − I))
```

| Model | `mobility` α | `elongation` ε | In a shear | Where it is stretched |
|---|---|---|---|---|
| Oldroyd-B (Oldroyd 1950) | 0 | 0 | a constant viscosity | no steady stress from λε̇ = ½ on |
| Giesekus (1982) | above 0 | 0 | thins | a stretching viscosity of at most about 2η/α |
| Phan-Thien–Tanner (1977, 1978) | 0 | above 0 | thins | the same by 2η/ε; with `exponential` it thins again |

Use several modes for a melt whose relaxation spreads over decades, as a rheometer's fit gives them. The
fluid's own viscosity is the solvent's, or that of the modes too quick to matter; a melt has little.

**The logarithm.** c grows exponentially towards a wall or behind a body, which polynomials cannot follow,
and a c that is no longer positive ends the solve. Its logarithm s grows linearly and any s has a
positive c (Fattal and Kupferman 2004). s is linear on each element, like the pressure, and leans upwind
as the heat does.

**The forces.** The viscosity of the modes at rest is added to the matrix on the velocities and taken off
again on a smoothed rate D̄, linear between the corners (Guénette and Fortin 1995). It steadies the forces,
vanishes as the mesh is refined, and keeps one matrix, factored once, for the whole solve.

**The iterations.** Each solves the flow under the last stress and moves every corner's s a step towards
the steady one, as large as the rates at that corner allow. It ends when s changes by less than 1e-6 in a
relaxation time, or 1e-6 of the strain in one where that is small, and the forces and the divergence are left over by less than 1e-6 of the largest. That
takes some hundreds of quick iterations, whatever the mesh; it is refused after 20 000, or at once when the
stress grows without end.

**The boundary.** Nothing is given where the melt comes in: it is taken to come out of a long channel like
the opening, with the stress it has there. An opening's `pressure` is the melt's own, without the
polymer's stress across the opening, which the channel beyond carries on.

**How well it does.** In a slit at a Weissenberg number of 1 at the wall, four elements across half the
height have the velocity to 0.5 % and the tension to 0.8 %, and eight to a quarter of that. The drag of a
cylinder half as wide as its channel (Hulsen, Fattal and Kupferman 2005) comes to within 0.5 % at a
Weissenberg number of 0.1 and 1.2 % at 0.3 with eight elements from the cylinder to a square round it, and
0.2 % and 0.5 % with fourteen (in the two-dimensional program the solver's tests are checked against).

**Reynolds number.** ρUD/μ, with U the largest velocity, D four times the volume over the walls'
area, and μ the viscosity at the root mean square shear rate. Above 1 the reply warns that the inertia
left out matters. It needs the material's density.

## Limitations

- The solids are at rest and touch the fluid perfectly: no contact resistance, no heat made in them, and no
  wire or screw that carries heat along as it moves.
- No latent heat, and no frozen layer: a Cross-WLF melt below D₂ − A₂ is refused.
- The temperature is linear between corners and a melt's changes fast near a wall, so use several
  elements through the layer there, thinner towards the wall.
- One connected fluid: parts that do not touch flow on their own, so solve each with its `region`.
- An elastic melt has one temperature, that its modes were measured at, and a Newtonian solvent: no
  `temperature` or `temperatures` with it. The lattice and the finite-volume solver refuse its material.
- The tension of an elastic melt rises steeply at a wall and behind a body, and without limit at a sharp
  corner, where it depends on the mesh. Refine there until what you read stops moving. An Oldroyd-B mode
  may have no steady flow where it is stretched: give it a mobility or an elongation.
- There is no free surface, so no die swell.
- The walls hold the fluid: there is no slip.
- Gravity is left out.
- What `draw` shows is a picture of one solve: it belongs to no step, and the commands that read a step's
  result do not see it.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/creeping.rs` | `CREEPING_FLOW` spec, `run` |
| `crates/engine/src/cmd/draw.rs` | `draw`, nodal fields shown without a step |
| `crates/solver/src/creeping.rs` | `solve_creeping_flow`, `CreepingInput`, `Opening`, `GivenVelocity`, `CreepingResult` |
| `crates/solver/src/creeping/heat.rs` | `GivenTemperature`, `ConductingSolid`, `CreepingHeat`, the temperatures' equations |
| `crates/solver/src/creeping/elastic.rs` | `CreepingPolymer`, the conformation's march to the steady flow and its pull |
| `crates/fem/src/creeping.rs` | `Flow`, the element's viscous forces, tangent, coupling, heat and polymer |
| `crates/fem/src/polymer.rs` | a mode's stress and the change of its conformation's logarithm |
| `crates/model/src/materials.rs` | `Fluid`, the viscosities |
| `crates/model/src/polymer.rs` | `PolymerMode` |

## References

- R. B. Bird, R. C. Armstrong, O. Hassager. *Dynamics of Polymeric Liquids*, vol. 1: *Fluid Mechanics*, 2nd ed. Wiley, 1987.
- A. N. Brooks, T. J. R. Hughes. *Streamline upwind/Petrov–Galerkin formulations for convection dominated flows with particular emphasis on the incompressible Navier–Stokes equations.* Comput. Methods Appl. Mech. Eng. 32:199–259, 1982.
- T. E. Tezduyar, Y. J. Park. *Discontinuity-capturing finite element formulations for nonlinear convection-diffusion-reaction equations.* Comput. Methods Appl. Mech. Eng. 59:307–325, 1986.
- R. Fattal, R. Kupferman. *Constitutive laws for the matrix-logarithm of the conformation tensor.* J. Non-Newtonian Fluid Mech. 123:281–285, 2004.
- H. Giesekus. *A simple constitutive equation for polymer fluids based on the concept of deformation-dependent tensorial mobility.* J. Non-Newtonian Fluid Mech. 11:69–109, 1982.
- R. Guénette, M. Fortin. *A new mixed finite element method for computing viscoelastic flows.* J. Non-Newtonian Fluid Mech. 60:27–52, 1995.
- M. A. Hulsen, R. Fattal, R. Kupferman. *Flow of viscoelastic fluids past a cylinder at high Weissenberg number: stabilized simulations using matrix logarithms.* J. Non-Newtonian Fluid Mech. 127:27–39, 2005.
- J. G. Oldroyd. *On the formulation of rheological equations of state.* Proc. R. Soc. Lond. A 200:523–541, 1950.
- N. Phan-Thien. *A nonlinear network viscoelastic model.* J. Rheol. 22:259–283, 1978.
- N. Phan-Thien, R. I. Tanner. *A new constitutive equation derived from network theory.* J. Non-Newtonian Fluid Mech. 2:353–365, 1977.
- R. Nahme. *Beiträge zur hydrodynamischen Theorie der Lagerreibung.* Ing.-Arch. 11:191–209, 1940.
- L. Graetz. *Über die Wärmeleitungsfähigkeit von Flüssigkeiten.* Ann. Phys. 261(7):337–357, 1885.
- C. Taylor, P. Hood. *A numerical solution of the Navier–Stokes equations using the finite element technique.* Comput. Fluids 1:73–100, 1973.
- R. T. Rockafellar. *Augmented Lagrangians and applications of the proximal point algorithm in convex programming.* Math. Oper. Res. 1(2):97–116, 1976.
- R. J. Vanderbei. *Symmetric quasidefinite matrices.* SIAM J. Optim. 5(1):100–113, 1995.
