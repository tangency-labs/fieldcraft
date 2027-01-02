# Nozzles and supersonic flow

`solve.gas_flow` finds the steady flow of a compressible gas between two walls, with its shocks and
expansions: a rocket or steam nozzle and its thrust, a diffuser, an inlet ramp, a corner, a cone in a
supersonic stream. The walls are lines of points, in a plane or turned about an axis.

| | |
|---|---|
| **Commands** | `solve.gas_flow` |
| **Step procedure** | none: it takes no mesh, no material and no step, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Cell-centred finite volumes of the Euler equations, HLLC fluxes, limited linear reconstruction, local time steps |
| **Verified by** | `crates/solver/tests/gas_flow.rs`: an oblique shock, a Prandtl–Meyer corner, a cone (Taylor–Maccoll), the de Laval nozzle choked, with a shock and subsonic |

Flow with viscosity well below the speed of sound is for the [lattice Boltzmann](lattice-boltzmann.md) and
[finite-volume](finite-volume-analysis.md) solvers.

## Synopsis

A conical nozzle with a throat of 20 mm radius, fed at 10 bar and 600 K, at sea level:

```json
{"command": "solve.gas_flow", "params": {
  "upper": [[0, "40 mm"], ["60 mm", "20 mm"], ["200 mm", "30 mm"]],
  "symmetry": "axial",
  "inlet": {"type": "reservoir", "pressure": "10 bar", "temperature": "600 K"},
  "ambient_pressure": "1 bar"
}}
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `upper` | 2 to 1000 points [x, y] | — | the upper wall from the inlet to the outlet, x rising |
| `lower` | the same | y = 0 | the lower wall, from the same x to the same x; y = 0 is the plane or the axis of symmetry |
| `symmetry` | `plane` or `axial` | `plane` | `axial` turns the walls about y = 0, and y is the radius |
| `depth` | above 0 | 1 m | of a plane flow |
| `inlet` | `reservoir` or `stream` | — | gas at rest upstream, by its total `pressure` and `temperature`; or a uniform stream along x, by its `mach` number (up to 30) and static `pressure` and `temperature` |
| `outlet_pressure` | above 0 | none | what the gas takes where it leaves slower than sound |
| `ambient_pressure` | 0 and above | the outlet pressure, or 0 | comes off the thrust |
| `heat_ratio` | above 1, to 3 | 1.4 | γ |
| `gas_constant` | above 0 | 287.05 J/(kg·K) | R, 8.314 J/(mol·K) over the molar mass |
| `cells_along`, `cells_across` | 4 to 4000, 4 to 1000 | 100, 20 | 400 000 cells at most; every corner of a wall is on a line of the grid, so there may be a few more along |
| `limiter_threshold` | 0 to 100 | 5 | K, below |
| `max_steps` | 1 to 1 000 000 | 20 000 | when to stop short of a steady flow |
| `tolerance` | between 0 and 1 | 1e-4 | the share of its largest value to which the change per step has to fall |
| `field` | 0, 2 to 200 | 0 | points listed each way of the flow |
| `threads` | | | as for the other solvers |

A nozzle that runs supersonic to its end needs no `outlet_pressure`. With one, the solver finds whether the
flow stays subsonic, or chokes and has a shock inside. A flow that is supersonic at the outlet does not feel
the pressure there: oblique shocks and plumes outside the nozzle are not part of the grid.

## Results

| Field | Meaning |
|---|---|
| `stations` | along the flow: `x`, the `area`, the averages of `mach` and `pressure` over the area and of `total_pressure` over the mass flow |
| `lower`, `upper` | along each wall: `x`, `y`, `pressure`, and the `mach` number of the cell next to it |
| `forces` | [x, y] of the gas on each wall; round an axis y is 0 |
| `mass_flow` | `inlet` and `outlet`; how far they differ tells how steady the flow is |
| `impulse` | ∫ (p + ρu²) dA, `inlet` and `outlet`; their difference is the force on the walls along x |
| `thrust` | the outlet's impulse less the ambient pressure on its area |
| `total_pressure_kept` | the total pressure at the outlet over that at the inlet: what the shocks leave |
| `max_mach`, `converged`, `steps`, `residual`, `warnings` | |
| `field` | with `field` n: `x`, `y`, `pressure`, `mach`, `temperature`, `density` and `velocity`, a row per station from the lower wall to the upper one |

## Theory

The gas is perfect, p = ρRT with a constant γ, and has no viscosity and conducts no heat. The grid's lines
across are straight at stations along x, and cut into equal parts. Each cell keeps its mass, momentum and
energy; what crosses a side is the HLLC flux (Toro, Spruce & Speares 1994) with Einfeldt's (1988) signal
speeds, between states taken to the side by limited slopes (van Leer 1979). The slope from the differences
a and b to the two neighbours is that of van Albada, van Leer & Roberts (1982):

```text
s = (a (b² + ε²) + b (a² + ε²))/(a² + b² + 2ε²),   ε² = (K/n)³
```

in shares of the entering gas's density, sound speed and ρc². The threshold ε is of Venkatakrishnan (1993),
with n the cells along or across. With K = 0 the limiter switches to and fro at a shock and the flow may
never settle; a large K lets it overshoot there.

Round an axis the areas and volumes are those swept by a radian, and the radial momentum gains the pressure
times the cell's plane area, so that a uniform stream stays uniform to round-off. A wall's pressure is that
of the Riemann problem between the gas at the wall and its mirror image. From a reservoir the gas enters
along x with the reservoir's total state and the Riemann invariant that comes from inside; where it leaves
slower than sound it takes the outlet's pressure (Hirsch 1990, ch. 19), but not one below that at which it
would leave at its own speed of sound: such an outlet is choked, and a lower pressure outside changes nothing.

Every cell marches at its own time step with Heun's method and a Courant number of 0.8, halved and begun
again should a cell run out of gas. The states on the way mean nothing. The result does not depend on the
number of threads.

## Validation

| Case | Cells | Compared with | Test's bound |
|---|---|---|---|
| Ramp of 10° at Mach 2 | 30 × 20 | pressure behind the oblique shock, 1.7066 | 1 % |
| Corner of 10° at Mach 2 | 30 × 20 | Prandtl–Meyer expansion to Mach 2.385, 0.548 | 1 % |
| Cone of 15° at Mach 2 | 60 × 40 | Taylor & Maccoll (1933), 1.567 | 1 % |
| Nozzle of area ratio 1.5 into a vacuum | 40 × 6 | flow in one dimension: mass flow; Mach 1.854 | 0.5 %; 3 % |
| The same against 0.75 p₀ | 40 × 6 | place of the shock and the total pressure behind it | 0.4 of a length of 10; 0.01 p₀ |
| The same against 0.9 p₀ | 40 × 6 | mass flow of the subsonic nozzle | 2 % |

The difference between the flow in one dimension and a real nozzle's is part of the last three.

## Limits

- No viscosity: no friction, heat transfer to the walls, boundary layers or separation. An overexpanded
  nozzle separates before the shock that this solver puts at its place.
- The gas flows along x between two walls that do not turn back; bodies in the stream, blunt noses and plumes
  are out of reach, and so is a flow that never becomes steady.
- A stream that the channel cannot swallow pushes a shock out through the inlet: the flow then does not
  settle, or its mass flow in differs from the stream's.
- A wholly subsonic flow takes several times as many steps, and the scheme is not for Mach numbers below
  about 0.1.
- One perfect gas: no reactions, condensation or change of γ with temperature.

## References

- B. Einfeldt. On Godunov-type methods for gas dynamics. *SIAM J. Numer. Anal.* 25 (1988) 294–318.
- C. Hirsch. *Numerical Computation of Internal and External Flows*, vol. 2. Wiley 1990.
- G. I. Taylor, J. W. Maccoll. The air pressure on a cone moving at high speeds. *Proc. R. Soc. Lond. A* 139
  (1933) 278–311.
- E. F. Toro, M. Spruce, W. Speares. Restoration of the contact surface in the HLL-Riemann solver. *Shock
  Waves* 4 (1994) 25–34.
- G. D. van Albada, B. van Leer, W. W. Roberts. A comparative study of computational methods in cosmic gas
  dynamics. *Astron. Astrophys.* 108 (1982) 76–84.
- B. van Leer. Towards the ultimate conservative difference scheme V. *J. Comput. Phys.* 32 (1979) 101–136.
- V. Venkatakrishnan. On the accuracy of limiters and convergence to steady state solutions. AIAA Paper
  93-0880, 1993.
