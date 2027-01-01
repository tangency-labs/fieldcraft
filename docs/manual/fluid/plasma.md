# Plasma flow

`solve.plasma` follows a plasma that conducts perfectly, or without a magnetic field a gas, as it moves in a plane:
blasts, jets, shear layers, waves and turbulence, with their shocks. Nothing changes along Z, but the velocity and the
field may have Z parts.

| | |
|---|---|
| **Command** | `solve.plasma` |
| **Step procedure** | none: it takes no model and no mesh, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64, threads) |
| **Method** | Finite volumes of second order on cells that are square when the Y count fits, with the HLLD flux (HLLC without a field), van Leer's limited slopes, Heun's steps and constrained transport of the field |
| **Verified by** | `crates/solver/tests/plasma.rs`: an oblique Alfvén wave against its exact solution, a tube along each side against `solve.shock_tube`, a bursting cylinder against the solution along its radius, the symmetry of the Orszag–Tang vortex, the balance of mass and energy, the divergence of the field |

## Synopsis

A cylinder of hot plasma bursts in a field along X:

```json
[
  {"command": "solve.plasma", "params": {
    "size": ["1 m", "1 m"], "cells": 200,
    "background": {"density": "1e-6 kg/m³", "pressure": "10 Pa", "magnetic_field": ["10 mT", 0, 0]},
    "regions": [{"shape": {"type": "circle", "center": ["500 mm", "500 mm"], "radius": "100 mm"},
                 "density": "1e-6 kg/m³", "pressure": "1 kPa"}],
    "duration": "10 us", "path": "blast.vti"}}
]
```

`blast.vti` opens in ParaView and other readers of VTK images.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `size` | two positive lengths | — | the plane's width and height, from its lower left corner at 0 |
| `cells` | 4 to 4000 | 200 | cells along X; along Y the number that fits the height, rounded to a whole number, so the cells are rectangular when it does not fit exactly; at most 4 million in all |
| `heat_ratio` | above 1, at most 10 | 5/3 | the ratio of the specific heats, γ |
| `background` | `density`, `pressure`, `velocity`, `magnetic_field` | — | the gas at the start, outside the regions |
| `regions` | up to 50 of `shape`, `density`, `pressure`, `velocity` | none | circles and rectangles where the gas starts in another state; later ones cover earlier ones |
| `velocity_waves` | up to 20 of `amplitude`, `periods_x`, `periods_y`, `phase` | none | sine waves added to the velocity |
| `field_waves` | the same, with an `amplitude` [in the plane, along Z] | none | sine waves added to the field |
| `sides` | `x` and `y`, each `open` or `periodic` | `open` | whether the gas flows on through the sides or comes back by the opposite ones |
| `duration` | positive | — | the time to follow the plasma for |
| `gauges` | up to 20 points | none | places whose state is given over time |
| `history_points` | 2 to 10 000 | 100 | about how many readings of the energies and each gauge |
| `field` | 0, or 2 to 200 | 0 | most points each way of the final state in the reply |
| `path` | a file name | none | writes the final state of every cell as a VTK image, in display units; needs square cells, so the Y count must fit exactly, and a value that is not a file name is refused |
| `threads` | 1 to 256 | the session's | threads; the result does not depend on them |

A wave is amplitude × sin(2π(`periods_x` x/width + `periods_y` y/height) + `phase`), the phase in degrees. The field of a wave
in the plane is across the way the wave goes, as a field without divergence must be, and turned to the left of it. The
field of `background` is the same everywhere at the start, in the regions too. A wave with fewer than two cells for each of its
periods, which the cells would show as a longer one, is refused.

The reply gives the `energy` for a unit of length along Z over time (`kinetic`, `internal`, `magnetic`), the
`gauges` with their `time`, `pressure`, `density`, `velocity` and `magnetic_field`, the final state in `field` when asked
for (rows along X, from the bottom), `mass_left`, the share of the mass that is still in the plane, `divergence`, the largest net flux of the
field out of a cell as a share of the largest through a side, and the number of `cells` and `steps`.

## Theory

The equations are those of ideal magnetohydrodynamics, as in [Shock tubes](shock-tube.md), in two dimensions:

```text
∂ρ/∂t + ∇·(ρv) = 0
∂(ρv)/∂t + ∇·(ρvv − BB/μ₀ + (p + B²/2μ₀) I) = 0
∂E/∂t + ∇·((E + p + B²/2μ₀) v − B (v·B)/μ₀) = 0
∂B/∂t + ∇×E = 0,   E = −v × B
```

A field with a divergence would push the plasma along its own lines, which nothing in nature does. So the field in the plane is not kept in
the cells but on their sides, and changes by the electric field at their corners (Evans and Hawley 1988): what
enters a cell by one side leaves by another, but for round-off. The electric field at a corner is put together from the four
fluxes round it with the gradients of the side the gas comes from (Gardiner and Stone 2005).

The time steps are 0.4 of what the fastest wave needs to cross a cell both ways.

## Accuracy

An Alfvén wave oblique to the grid that goes once round comes back with an error that falls 3.6 times when the cells are
halved, from 32 to 64 along a wavelength's side. A tube laid along a side of the plane gives the shock tube's own solution within 0.001 of it
on average on 200 cells. A cylinder that bursts at ten times the pressure round it is, on 100 × 100 cells, within 0.05 of the density and
the pressure that the solution along the radius has on average, where the largest are 1.9 and 2.5. Shocks are two or three cells wide.

## Limitations

- No walls and no bodies in the plane: the sides are open or periodic. An open side sends back a little of what meets it aslant.
- The plasma has no resistance and no viscosity. Where opposite field lines meet they still reconnect, by the error of the
  cells: how fast says nothing about a real plasma.
- Ions and electrons share one temperature; no heat conduction, no radiation and no ionisation.
- A very low pressure beside a strong field or a fast motion can be lost to round-off and shocks: the command stops and says so.
- Waves slower than a tenth of the speed of light: the equations are not relativistic.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/plasma.rs` | `PLASMA` spec, `run`, the image |
| `crates/solver/src/plasma.rs` | `solve_plasma`, `PlasmaInput`, `PlasmaResult` |
| `crates/solver/src/shock_tube.rs` | the flux between two states |

## References

- C. R. Evans, J. F. Hawley. *Simulation of magnetohydrodynamic flows: a constrained transport method.* Astrophys. J. 332:659–677, 1988.
- T. A. Gardiner, J. M. Stone. *An unsplit Godunov method for ideal MHD via constrained transport.* J. Comput. Phys. 205:509–539, 2005.
- T. Miyoshi, K. Kusano. *A multi-state HLL approximate Riemann solver for ideal magnetohydrodynamics.* J. Comput. Phys. 208:315–344, 2005.
- G. Tóth. *The ∇·B = 0 constraint in shock-capturing magnetohydrodynamics codes.* J. Comput. Phys. 161:605–652, 2000.
- S. A. Orszag, C.-M. Tang. *Small-scale structure of two-dimensional magnetohydrodynamic turbulence.* J. Fluid Mech. 90:129–143, 1979.
