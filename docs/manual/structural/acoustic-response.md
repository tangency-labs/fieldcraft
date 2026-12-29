# Acoustic response

`solve.acoustic_response` finds the steady sound that moving walls make in the air or water of a
closed space, at each frequency of a sweep: how loud it is, where, and how much a lining takes out of
it. A loudspeaker in its box, a shaking panel of a cabin, a piston in a duct.
[Acoustic modes](acoustic-modes.md) finds the frequencies at which the same space rings.

| | |
|---|---|
| **Commands** | `solve.acoustic_response` |
| **Step procedure** | none: it takes the mesh as it is, and stores nothing |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | Galerkin finite elements for the Helmholtz equation, one complex pressure per node; one complex symmetric LDLᵀ factorization per frequency |
| **Verified by** | `crates/solver/tests/acoustic_response.rs`: a tube with a piston and a lined, rigid or open end, a pulsating sphere |

## Synopsis

Mesh the **fluid**, not the walls, and name the faces that move and absorb. A duct with a piston at
one end that goes on for ever at the other:

```json
[
  {"command": "mesh.block", "params": {"body": "Duct", "kind": "hex20", "divisions": [12, 1, 1],
    "corners": [[0, 0, 0], [1000, 0, 0], [1000, 50, 0], [0, 50, 0],
                [0, 0, 50], [1000, 0, 50], [1000, 50, 50], [0, 50, 50]],
    "faces": {"4": "end", "6": "piston"}}},
  {"command": "model.set.create", "params": {"name": "Piston", "geometry": [{"body": "Duct", "face": "piston"}]}},
  {"command": "model.set.create", "params": {"name": "End", "geometry": [{"body": "Duct", "face": "end"}]}},
  {"command": "solve.acoustic_response", "params": {"sound_speed": "343 m/s", "density": "1.2 kg/m³",
    "start_hz": 100, "stop_hz": 200, "points": 3,
    "moving": [{"set": "Piston", "velocity": "10 mm/s"}],
    "linings": [{"set": "End", "resistance": 1}]}}
]
```

The pressure has the amplitude ρcv = 4.12 Pa everywhere, a level of 103.3 dB.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `sound_speed` | above 0 | — | the speed of sound c in the fluid: 343 m/s in air and 1482 m/s in water at 20 °C |
| `density` | above 0 | — | the fluid's density ρ: 1.2 kg/m³ for air and 998 kg/m³ for water at 20 °C |
| `start_hz`, `stop_hz` | above 0 | the stop is the start | the sweep's ends |
| `points` | 1 to 10 000 | 1 | its frequencies, both ends included; each is one factorization |
| `spacing` | `linear`, `log` | `linear` | how they are spaced |
| `moving` | rows of `set`, `velocity` | — | sets of faces and the amplitude of their velocity along the normal, into the fluid; negative for a wall half a turn out of phase |
| `linings` | rows of `set`, `resistance`, `reactance` | none | sets of faces that absorb, by their specific impedance (below) |
| `set` | a set of solid elements | every solid element | the fluid |
| `open` | sets of faces (or nodes) | none | where the pressure is zero |
| `nodes` | up to 1000 labels | none | nodes whose pressure the reply gives |
| `reference_pressure` | above 0 | 20 µPa | the pressure at 0 dB; 1 µPa is the custom in water |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.harmonic` |

A face that is in none of the sets is a rigid wall. A face may move and be lined: the lining then sits
on the moving wall. The faces must be on the fluid's surface, and in one set of `moving` and one of
`linings` at most.

For each frequency the reply gives the `rms_pressure` (over time and over the volume) and its
`level`, the `peak` amplitude and its node, the mean `power` that the moving walls put in, what each
lining `absorbed`, in the order of `linings`, and at each of the `nodes` the `amplitude`, the
`phase` in degrees ahead of the walls' velocity, and the `level`.

## Theory

Every quantity is the real part of its complex amplitude times e^{iωt}. In the fluid, with k = ω/c,

```text
∇²p + k² p = 0
∂p/∂n = iωρ v        on a wall moving into the fluid at v
∂p/∂n = −(ik/ζ) p    on a lining
p = 0                on an open face
```

ζ = r + ix is the lining's **specific impedance**: the pressure on it over the velocity into it,
divided by ρc. A lining answers to the pressure at each point alone (it is *locally reacting*), and a
plane wave at right angles to it loses the share

```text
α = 4r / ((1 + r)² + x²)
```

of its power. When only an absorption coefficient α is known, r = (1 + √(1 − α))/(1 − √(1 − α)) with
x = 0 has it, though not the lining's true phase. r = 1, x = 0 takes such a wave whole. A wave that
meets the wall at a slant is partly sent back whatever ζ is.

One pressure per node gives the complex symmetric system (K − k²M + ik Σ C/ζ) p = iωρ Σ v ∫ N dS,
with K = ∫ ∇Nᵀ∇N dV, M = ∫ NᵀN dV and C = ∫ NᵀN dS over each lining. It is factored once per
frequency, and the solution refined; one that does not solve the system to 1e-8 is refused.

The power the walls put in is ½ Re ∫ p v̄ dS, and each lining takes ½ Re(1/ζ)/(ρc) ∫ |p|² dS. The two
are equal in the discrete solution whatever the mesh, so that they agree does not say the mesh is
fine enough.

**Mesh size.** As for the [modes](acoustic-modes.md#theory): about ten nodes a wavelength for linear
elements, far fewer for quadratic ones. The reply warns when the top of the sweep has less.

## Limitations

- The walls' motion is given: the pressure does not push back on them. That is right for air on a
  stiff panel and wrong for water on a thin one, which [vibroacoustic response](vibroacoustic.md)
  solves.
- No sound is lost in the fluid itself. Without a lining the pressure is unbounded at the cavity's
  natural frequencies: a warning says so, and a frequency on one is refused.
- An impedance is one number over the sweep. Where a lining's changes with frequency, solve each
  band with its own.
- To end a mesh in open space, r = 1 is exact only for waves at right angles to it. At a distance b
  from a small source, ζ = ikb/(1 + ikb) takes a spherical wave whole.
- One speed of sound and density in the whole fluid, and no flow in it.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/acoustic.rs` | `ACOUSTIC_RESPONSE` spec, `run_response` |
| `crates/solver/src/acoustic_response.rs` | `solve_acoustic_response`, `AcousticResponseInput`, `MovingWall`, `Lining`, `AcousticFrame`, `AcousticResponse` |
| `crates/solver/src/acoustic.rs` | `Cavity`, the fluid's elements and matrices |
| `crates/fem/src/heat.rs` | `Conduction`, `face_weights`, `face_film`, the element and face matrices |
| `crates/solver/src/ldlt.rs` | `LdltFactor`, the complex symmetric factorization |

## References

- A. D. Pierce. *Acoustics: An Introduction to Its Physical Principles and Applications*, 3rd ed. Springer, 2019.
- H. Kuttruff. *Room Acoustics*, 5th ed. Spon Press, 2009.
- F. Ihlenburg. *Finite Element Analysis of Acoustic Scattering.* Springer, 1998.
- ISO 1683:2015. *Acoustics — Preferred reference values for acoustical and vibratory levels.*
