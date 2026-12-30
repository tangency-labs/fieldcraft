# Particle traces

`results.particles` follows particles through a solved lattice fluid step: massless tracers that
move with the fluid, or small spheres (dust, droplets, sand, bubbles) that lag it, settle and hit
walls. It draws their paths and counts where they end.

| | |
|---|---|
| **Command** | `results.particles` |
| **Step procedure** | `"fluid"` (lattice Boltzmann) |
| **Code** | `crates/engine/src/flow/particles.rs` |
| **Method** | Maxey–Riley equation of motion with Schiller–Naumann drag, by an exponential Rosenbrock step |
| **Verified by** | the tests in `crates/engine/src/flow/particles.rs` (below) |

## Synopsis

```json
[
  {"command": "results.particles", "params": {"step": "Run", "count": 200}},
  {"command": "results.particles", "params": {"step": "Run", "count": 200,
    "diameter": 0.05, "density": 2.65e-9}},
  {"command": "results.particles", "params": {"step": "Run", "unsteady": true, "start": 0.5,
    "seeds": [[10, 0, 20]], "return_points": true}},
  {"command": "results.particles", "params": {"show": false}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the one shown | The fluid step. |
| `show` | bool | `true` | `false` hides the particles. |
| `diameter`, `density` | above 0 | massless tracers | The spheres' diameter and density; given together. |
| `fluid_density` | above 0 | the density the step was solved with | Needed when the result does not hold it. |
| `fluid_viscosity` | above 0 | the step's Newtonian material, as it is in the model now | Dynamic viscosity; needed for a shear-dependent fluid. |
| `gravity` | `[x, y, z]` | standard gravity along −z | Gravity on the spheres; `[0, 0, 0]` for none. The flow's own gravity is not read. |
| `velocity` | `[x, y, z]` | the fluid's | The spheres' velocity at their release. |
| `unsteady` | bool | `false` | `false`: through the frame shown, held still. `true`: through the saved frames in time. |
| `start` | time | the first frame | The release, on the frames' clock (`unsteady` only). |
| `duration` | above 0 | none | The longest a particle is followed. |
| `seeds`, `line`, `count` | | 64 on the inlet face | Where they are released, as for `results.streamlines` ([Fluid results](fluid-results.md)). |
| `max_steps` | 1 to 100 000 | 4000 | Steps per particle. |
| `return_points` | bool | `false` | List each path in the reply. |
| `frame` | 0 … last | as shown | The frame shown. |

Every call sets all of these afresh. Tracers in a held frame run along its streamlines, so hide the
streamlines (`results.streamlines` with `show: false`) to see them. With `unsteady` the paths are
drawn up to the time of the frame shown, with a dot where each particle is, and `results.animate`
moves them.

## Theory

A tracer moves as dx/dt = u(x, t). A rigid sphere of diameter d and density ρp in a fluid of density
ρf and viscosity μ follows the equation of motion of Maxey & Riley (1983), without its history term:

(ρp + ρf/2) dv/dt = 18 μ φ(Re) / d² (u − v) + (ρp − ρf) g + 3/2 ρf Du/Dt

The terms are drag, weight less buoyancy, and the force of the fluid's own acceleration; ρf/2 and
the half in 3/2 are the added mass of a sphere. φ corrects Stokes' drag for the Reynolds number
Re = ρf |u − v| d / μ: 1 + 0.15 Re^0.687 up to 1000 (Schiller & Naumann 1933), and above it the
constant drag coefficient 0.44 (Clift, Grace & Weber 1978). The reply's `relaxation_time`,
(ρp + ρf/2) d² / (18 μ), is how long a sphere takes to follow the fluid at a small Reynolds number;
one much longer than the time the flow takes past an obstacle means particles that hit it.

## Algorithm

1. The velocity is interpolated trilinearly between cell centres, with solid cells at rest, and
   linearly in time between frames. Du/Dt is its change between the frames plus the central
   difference over a cell along the fluid's path.
2. A step crosses about half a cell at most and ends on each frame it reaches.
3. A tracer takes Kutta's third-order rule, its step halved until the midpoint rule gives the same
   velocity to 1 % of the speed. A sphere takes an exponential Rosenbrock step (Hochbruck &
   Ostermann 2010): the equation solved exactly with the drag linear about the slip the step
   starts with, the fluid's velocity linear in time and the other forces held at their values
   halfway. It stays stable however short the relaxation time is. Its step is halved until what the
   linear drag and the linear velocity leave out is at most 0.3 % of the speed. So a particle let go
   from rest, or where the fluid hardly moves, is followed as it gathers speed.
4. A path ends where its line first crosses a face of the box or of a solid cell, when nothing moves
   it, at its `duration` or the last frame, or at its caps (2000 particles, 2 000 000 points in all).

## Output

`traced` in the reply holds:

| Key | Meaning |
|---|---|
| `particles`, `points`, `seeds`, `no_start` | Paths, their points, the seeds, and the seeds outside the fluid (or, for tracers in a held frame, in still fluid). |
| `ended` | How many ended at an `open_face` (inlet or outlet), a `closed_face` (wall, symmetry or periodic), an `obstacle`, `still`, out of `time`, at the `step_cap` or `budget`, or `lost`. |
| `faces` | How many ended on each face of the box. |
| `relaxation_time`, `reynolds` | For spheres: the relaxation time and the largest Reynolds number met. |
| `paths` | With `return_points`: each path's `points`, `times` since its release, `speed` and `end`, whole paths up to 100 000 points in all (`paths_omitted` counts the rest). |

`ended.obstacle` over `particles` is the share of the released particles the obstacles catch.

## Verification

| Case | Reference | Test |
|---|---|---|
| Tracer in u = x + 1/2 | x + 1/2 = eᵗ | `a_tracer_moves_with_the_fluid` |
| Tracer and light sphere in u = x − 3/2, let go at 10⁻⁴ from the still plane | x − 3/2 = 10⁻⁴ eᵗ | `a_particle_let_go_near_still_fluid_gathers_speed` |
| Tracer in u = t (x + 1/2), through the frames | x + 1/2 = exp(t²/2) | `a_tracer_follows_the_frames_in_time` |
| Sphere thrown into still fluid | x = v τ (1 − exp(−t/τ)) | `a_sphere_slows_in_still_fluid` |
| Dust settling in air | Stokes' speed | `spheres_settle_at_their_terminal_speed` |
| 1 mm steel ball in water | Drag equal to weight at Re = 379 | `spheres_settle_at_their_terminal_speed` |
| Light sphere in a heavy fluid | Starts at (ρf − ρp) g / (ρp + ρf/2) | `a_bubble_starts_with_its_added_mass` |
| Sphere as dense as the fluid | Moves with it | `a_neutral_sphere_moves_with_the_fluid` |

## Limitations

- One-way: the particles do not slow the fluid or meet each other, so the mixture must be dilute.
- No lift, Brownian motion or history force. In a turbulent flow the particles see the resolved
  velocity only, without dispersion by the eddies the model stands for.
- A particle ends when its centre reaches a wall: its radius is not counted, and it neither
  bounces nor slides. Thin walls (baffles) do not stop particles.
- A periodic face ends a path; the particle does not come back on the other side.
- The fluid's density is one number, also for an imported compressible flow.
- With a free surface only tracers are followed; finite-volume steps are not supported yet.

## References

- M. R. Maxey, J. J. Riley, "Equation of motion for a small rigid sphere in a nonuniform flow",
  *Physics of Fluids* 26 (1983) 883–889.
- L. Schiller, A. Naumann, "Über die grundlegenden Berechnungen bei der Schwerkraftaufbereitung",
  *Zeitschrift des Vereines Deutscher Ingenieure* 77 (1933) 318–320.
- R. Clift, J. R. Grace, M. E. Weber, *Bubbles, Drops, and Particles*, Academic Press, 1978.
- M. Hochbruck, A. Ostermann, "Exponential integrators", *Acta Numerica* 19 (2010) 209–286.
