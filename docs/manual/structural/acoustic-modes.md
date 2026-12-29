# Acoustic modes of a cavity

`solve.acoustic_modes` finds the frequencies at which the air or water in a closed space rings: a
room, a tank, a duct, a loudspeaker box, a car's cabin. Compare them with the
[natural frequencies](frequency.md) of the panels round it, and with the frequencies of fans,
pumps and engines, to see what will boom.

| | |
|---|---|
| **Commands** | `solve.acoustic_modes` |
| **Step procedure** | none: it takes the mesh as it is, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Galerkin finite elements for the Helmholtz equation, one pressure per node; shift-invert block Lanczos ([Natural frequencies](frequency.md#theory)) |
| **Verified by** | `crates/solver/tests/acoustic.rs`: rigid boxes, pipes with open ends, a rigid sphere |

## Synopsis

Mesh the **fluid**, not the walls. Millimetres here, so the speed of sound is in mm/s; a value with
its unit works in any units.

```json
[
  {"command": "mesh.block", "params": {"body": "Pipe", "kind": "hex20", "divisions": [12, 1, 1],
    "corners": [[0, 0, 0], [1000, 0, 0], [1000, 50, 0], [0, 50, 0],
                [0, 0, 50], [1000, 0, 50], [1000, 50, 50], [0, 50, 50]],
    "faces": {"4": "mouth"}}},
  {"command": "model.set.create", "params": {"name": "Mouth", "geometry": [{"body": "Pipe", "face": "mouth"}]}},
  {"command": "solve.acoustic_modes", "params": {"sound_speed": "343 m/s", "open": ["Mouth"], "modes": 3}}
]
```

The pipe, 1 m long and closed at one end, sounds at a quarter of a wave and its odd multiples:
85.75, 257.25 and 428.75 Hz.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `sound_speed` | above 0 | — | the speed of sound in the fluid at its temperature: 343 m/s in air and 1482 m/s in water at 20 °C |
| `modes` | 1 to 1000 | 6 | how many to find, lowest first |
| `set` | a set of solid elements | every solid element | the fluid |
| `open` | sets of faces (or nodes) | none | where the pressure is zero: an opening to a large space |
| `nodes` | up to 1000 labels | none | nodes whose pressure the reply gives |
| `max_dofs`, `max_factor_entries`, `max_iterations`, `threads` | | | as for `solve.frequency` |

The reply gives, for each mode, its `frequency`, the `wavelength` of a plane wave at it,
`nodes_per_wavelength`, the `peak` node, where the pressure is largest, and the `pressure` at the
`nodes` asked for, as a share of the largest: 0 on a nodal surface, negative where it is out of
phase. `uniform` counts the closed parts of the cavity, and `volume` is the fluid's, a check that
the right elements were taken.

## Theory

Small pressure changes p in a still, uniform fluid follow the wave equation; at one frequency

```text
∇²p + (ω/c)² p = 0,   ∂p/∂n = 0 on a rigid wall,   p = 0 on an open face
```

With one pressure per node this is K p = (ω/c)² M p, K = ∫ ∇Nᵀ∇N dV and M = ∫ NᵀN dV. The density
of the fluid does not enter. A rigid wall is what a face is when nothing is said about it. A closed
cavity also allows a uniform pressure at 0 Hz, which is no sound: it is counted and left out.

After the solve, the inertia of K − σM just below the highest mode found counts the modes there; a
warning says so if one was missed.

**Mesh size.** A wave needs about ten nodes to its length for linear elements to give its frequency
within about 2 %, always too high. Quadratic elements need far fewer. The reply warns from the first
mode the mesh is too coarse for.

## Limitations

- Rigid walls or open faces only: no flexible wall and no sound radiated away, so no damping.
  [Acoustic response](acoustic-response.md) has moving and absorbing walls. An open end really acts as if the pipe were a little longer (by about 0.6 of its
  radius for a thin-walled round one); add that length to the mesh if it matters.
- One speed of sound in the whole cavity, and no flow in it.
- Parts whose elements share no nodes are separate cavities, with a rigid wall between them, even
  where a tie joins them; a warning says so.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/acoustic.rs` | `ACOUSTIC_MODES` spec, `run_acoustic` |
| `crates/solver/src/acoustic.rs` | `solve_acoustic_modes`, `Cavity`, `AcousticInput`, `AcousticMode`, `AcousticResult` |
| `crates/fem/src/heat.rs` | `Conduction`, the element matrices |
| `crates/solver/src/eigen.rs` | `lanczos` |

## References

- A. D. Pierce. *Acoustics: An Introduction to Its Physical Principles and Applications*, 3rd ed. Springer, 2019.
- H. Levine, J. Schwinger. *On the radiation of sound from an unflanged circular pipe.* Phys. Rev. 73(4):383–406, 1948 (the end correction).
- H. Kuttruff. *Room Acoustics*, 5th ed. Spon Press, 2009.
- F. Ihlenburg. *Finite Element Analysis of Acoustic Scattering.* Springer, 1998.
- F. Ihlenburg, I. Babuška. *Finite element solution of the Helmholtz equation with high wave number Part I: the h-version of the FEM.* Comput. Math. Appl. 30(9):9–37, 1995.
- T. J. R. Hughes. *The Finite Element Method.* Dover, 2000.
