# Magnetohydrodynamic ducts

`solve.mhd_duct` finds the flow of a liquid that conducts electricity, such as a liquid metal, along a
straight duct through a magnetic field: the channel of an electromagnetic pump or flow meter, the lithium
blanket of a fusion reactor. The field drives currents in the moving liquid, which brake it.

| | |
|---|---|
| **Command** | `solve.mhd_duct` |
| **Step procedure** | none: it takes the 2D mesh of the duct's section and a material, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Galerkin finite elements for the velocity along the duct and the currents' stream function; one sparse symmetric LDLᵀ |
| **Verified by** | `crates/solver/tests/mhd.rs`: Hartmann's channel with insulating, thin conducting and perfectly conducting walls; Shercliff's rectangular duct, whole at an angle and by a quarter; a round pipe without a field; the balance of the power |

## Synopsis

Mesh the duct's **section** in the XY plane; the liquid flows along Z. Half of a channel 10 mm deep, a
strip of it 2 mm wide, with 0.1 T across it:

```json
[
  {"command": "mesh.block", "params": {"body": "Strip", "kind": "quad8", "divisions": [1, 30],
    "corners": [[0, 0, 0], [2, 0, 0], [2, 5, 0], [0, 5, 0]],
    "edges": [{"corners": [1, 2], "name": "middle"}, {"corners": [2, 3], "name": "right"},
              {"corners": [3, 4], "name": "wall"}, {"corners": [1, 4], "name": "left"}]}},
  {"command": "model.set.create", "params": {"name": "Middle", "geometry": [{"body": "Strip", "edge": "middle"}]}},
  {"command": "model.set.create", "params": {"name": "Right", "geometry": [{"body": "Strip", "edge": "right"}]}},
  {"command": "model.set.create", "params": {"name": "Left", "geometry": [{"body": "Strip", "edge": "left"}]}},
  {"command": "model.material.create", "params": {"name": "Metal", "density": "6400 kg/m³",
    "fluid": {"type": "newtonian", "viscosity": "0.002 Pa·s"}}},
  {"command": "solve.mhd_duct", "params": {"material": "Metal", "conductivity": "3 MS/m",
    "field": [0, "0.1 T"], "pressure_gradient": "200 Pa/m", "symmetry": ["Middle", "Left", "Right"]}}
]
```

The Hartmann number is Ba√(σ/μ) = 19.4, and the mean velocity 122 mm/s.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `material` | a material with a Newtonian `fluid` | — | the liquid's viscosity, and its density for the Reynolds number |
| `conductivity` | positive | — | the liquid's electrical conductivity |
| `field` | [Bx, By] | — | the magnetic field across the duct, the same everywhere |
| `pressure_gradient` | not 0 | — | the pressure's fall per length; or |
| `flow_rate` | not 0 | — | the volume that flows through the meshed section |
| `walls` | rows of `set`, `conductivity` and `thickness` | none | walls that conduct; without the last two, perfectly |
| `symmetry` | sets of edges | none | straight planes that the field lies in or crosses at right angles |
| `set` | a set of elements | every 2D element | the section |
| `nodes` | up to 1000 labels | none | nodes whose velocity the reply gives |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.static` |

The elements are `tri3`, `tri6`, `quad4` or `quad8`. **Every edge in none of the sets is an insulating
wall.**

The reply gives the `pressure_gradient`, the `flow_rate`, the `area`, the `mean_velocity` and the
`max_velocity`, the largest current density `max_current`, the shares of the pumping power lost to friction
and to the currents in the liquid and in the walls (`losses`), the `hartmann` number and the `reynolds`
number. With symmetry planes the flow rate and the area are those of the part that is meshed.

**Mesh the layers.** Where the field enters a wall the velocity falls to zero in a Hartmann layer
√(μ/σ)/B thick, and most of the flow's resistance is there. The reply warns when the elements at a wall are
deeper than that layer.

## Theory

Far from the duct's ends the velocity w is along it and changes only over the section. The currents run in
the section; h is their stream function, j = (∂h/∂y, −∂h/∂x). The force along the duct and Ohm's law give
(Shercliff 1953)

```text
μ∇²w + B·∇h + G = 0,   ∇²h/σ + B·∇w = 0
```

with G the pressure's fall per length. The liquid sticks to the walls, w = 0. At an insulating wall h = 0;
at a wall of thickness t and conductivity σ_w, thin beside the duct, ∂h/∂n = −σh/(σ_w t) (Shercliff 1956);
at a perfect conductor ∂h/∂n = 0. Across a symmetry plane that the field crosses, h is odd and so 0 there;
across one that it lies in, h is even.

Scaled to the same size, the two equations have a symmetric quasi-definite matrix, solved once. The
pressure's power is the sum of the three losses to round-off, on any mesh.

The flow is taken as laminar. A strong field calms a liquid metal that would be turbulent without it: the
Hartmann layers stay laminar below a Reynolds number of about 380 on their own thickness (Moresco and
Alboussière 2004). The reply warns when the flow is above that and above the 2040 at which turbulence lasts
in a pipe (Avila et al. 2011).

The Hartmann number is Ba√(σ/μ), with a half the section's size along the field (its whole size where a
symmetry plane halves it), and the Reynolds number ρUD/μ, with D four times the area over the walls' length.

## Limitations

- The duct is straight and long, and the field the same along it: no entry into a magnet, no bend.
- The currents' own field is along the duct, where it does not act on the flow; the reply does not give it.
- No section with a hole, such as the gap between two pipes: the stream function's constant on the inner
  wall is not found.
- Walls that symmetry planes separate pass no net current between them, as in a channel whose side walls
  are far away and insulate.
- No current is fed in through electrodes, so a pump's own driving current is not modelled.
- Laminar flow only, at one temperature.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/mhd.rs` | `MHD_DUCT` spec, `run` |
| `crates/solver/src/mhd.rs` | `solve_duct`, `DuctInput`, `Drive`, `ConductingWall`, `DuctResult` |
| `crates/fem/src/mhd.rs` | `Duct`, the element's matrices, `edge_mass` |

## References

- J. Hartmann. *Hg-dynamics I: Theory of the laminar flow of an electrically conductive liquid in a homogeneous magnetic field.* Kgl. Danske Vidensk. Selsk. Mat.-Fys. Medd. 15(6), 1937.
- J. A. Shercliff. *Steady motion of conducting fluids in pipes under transverse magnetic fields.* Proc. Camb. Phil. Soc. 49:136–144, 1953.
- J. A. Shercliff. *The flow of conducting fluids in circular pipes under transverse magnetic fields.* J. Fluid Mech. 1:644–666, 1956.
- C. C. Chang, T. S. Lundgren. *Duct flow in magnetohydrodynamics.* Z. Angew. Math. Phys. 12:100–114, 1961.
- P. Moresco, T. Alboussière. *Experimental study of the instability of the Hartmann layer.* J. Fluid Mech. 504:167–181, 2004.
- K. Avila, D. Moxey, A. de Lozar, M. Avila, D. Barkley, B. Hof. *The onset of turbulence in pipe flow.* Science 333:192–196, 2011.
