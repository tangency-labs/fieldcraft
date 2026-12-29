# Creeping flow

`solve.creeping_flow` finds the steady flow of a fluid so viscous that its inertia does not count: a
polymer melt in a 3D printer's nozzle, an extrusion die or a mould's runner, grease in a gap, honey.
Such a flow is out of reach of the [lattice](lattice-boltzmann.md), whose time step shrinks as the
viscosity grows.

| | |
|---|---|
| **Commands** | `solve.creeping_flow` |
| **Step procedure** | none: it takes the mesh and a material, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Taylor–Hood finite elements (quadratic velocity, linear pressure); Picard then Newton iterations on the viscosity; sparse symmetric LDLᵀ |
| **Verified by** | `crates/solver/tests/creeping.rs`: Newtonian slits at any angle, power-law and Carreau pipes, a dragged film, a closed box under a lid |

## Synopsis

Mesh the **fluid**, not the die, with quadratic elements, and name its openings. Half of a slit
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

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `material` | a material with a `fluid` | — | its viscosity: Newtonian, power law, Carreau–Yasuda, Cross or Cross-WLF |
| `temperature` | above absolute zero | none | the fluid's temperature, the same everywhere; needed by Cross-WLF |
| `openings` | rows of `set` and `pressure` or `flow_rate` | none | where the fluid comes in and goes out; a flow rate is positive in and negative out |
| `velocities` | rows of `set`, `velocity` | none | moving walls, and inlets with a given velocity |
| `symmetry` | sets of faces | none | flat faces that nothing crosses and nothing drags at; a set with a `velocity` that meets one moves along it |
| `set` | a set of elements | every solid element | the fluid |
| `nodes` | up to 1000 labels | none | nodes whose velocity and pressure the reply gives |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

The elements are `tet10` or `hex20`; or, in a model without solids, the `tri6` or `quad8` of an
**axisymmetric section**, x the radius and y the axis, whose boundaries are sets of element edges. The
axis needs no set. Flow rates and powers are those of the whole ring.

**Every face in none of the sets is a wall** that the fluid sticks to. A face has one condition. A node
that a wall shares with an opening or a moving set is the wall's.

An **opening** is flat, and the fluid crosses it at right angles, as it would in a long channel that
goes on from it: put it a gap's height or so away from a corner or a change of section. At least one
opening has a pressure, which the others' are measured from. A flow with no opening, driven by a moving
wall alone, has its pressures measured from their mean.

The reply gives each opening's `pressure` and `flow_rate`, the `max_velocity`, the range of the
`pressure`, the largest `shear_rate` and the range of the `viscosity` at the integration points, the
`power` the flow turns into heat, the fluid's `volume` and the `reynolds` number.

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

**Reynolds number.** ρUD/μ, with U the largest velocity, D four times the volume over the walls'
area, and μ the viscosity at the root mean square shear rate. Above 1 the reply warns that the inertia
left out matters. It needs the material's density.

## Limitations

- One temperature: no heat carried or made in the fluid changes its viscosity. The `power` says how
  much is made; divide it by the mass flow and the specific heat for the mean rise.
- No elasticity of the melt, so no die swell and none of the extra pressure of a sudden contraction.
- One connected fluid: parts that do not touch flow on their own, so solve each with its `region`.
- The walls hold the fluid. There is no slip, and no free surface.
- Gravity is left out.
- The flow is not stored, so it cannot be drawn yet.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/creeping.rs` | `CREEPING_FLOW` spec, `run` |
| `crates/solver/src/creeping.rs` | `solve_creeping_flow`, `CreepingInput`, `Opening`, `GivenVelocity`, `CreepingResult` |
| `crates/fem/src/creeping.rs` | `Flow`, the element's viscous forces, tangent and coupling |
| `crates/model/src/materials.rs` | `Fluid`, the viscosities |

## References

- R. B. Bird, R. C. Armstrong, O. Hassager. *Dynamics of Polymeric Liquids*, vol. 1: *Fluid Mechanics*, 2nd ed. Wiley, 1987.
- C. Taylor, P. Hood. *A numerical solution of the Navier–Stokes equations using the finite element technique.* Comput. Fluids 1:73–100, 1973.
- R. T. Rockafellar. *Augmented Lagrangians and applications of the proximal point algorithm in convex programming.* Math. Oper. Res. 1(2):97–116, 1976.
- R. J. Vanderbei. *Symmetric quasidefinite matrices.* SIAM J. Optim. 5(1):100–113, 1995.
