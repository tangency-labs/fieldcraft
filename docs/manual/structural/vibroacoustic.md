# Vibroacoustic response

`solve.vibroacoustic` finds the steady vibration of a structure together with the sound in the air or
water it touches, at each frequency of a harmonic step. The structure moves the fluid and the fluid's
pressure pushes back: a panel that radiates, a tank full of water, the sound a wall lets through.
[Harmonic response](harmonic.md) leaves the fluid out, and [acoustic response](acoustic-response.md)
takes the walls' motion as given; both are right when the fluid is light and the structure stiff.

| | |
|---|---|
| **Commands** | `solve.vibroacoustic` |
| **Step procedure** | `harmonic` |
| **Solver** | `crates/solver` (CPU, f64) |
| **Method** | displacements in the structure and a pressure in the fluid, in one complex symmetric system; one LDLᵀ factorization per frequency |
| **Verified by** | `crates/solver/tests/vibroacoustic.rs`: a damped wall between two water columns, a pushed wall that radiates into water, a plate as a mass on a water column |

## Synopsis

Mesh the structure **and** the fluid, sharing the nodes where they touch. Give the structure its
material and section as usual, and leave the fluid **without a section**. A metal block pushed at one
end, with water behind it that goes on for ever:

```json
[
  {"command": "mesh.block", "params": {"body": "Metal", "kind": "hex20", "divisions": [2, 1, 1],
    "corners": [[0, 0, 0], [100, 0, 0], [100, 50, 0], [0, 50, 0],
                [0, 0, 50], [100, 0, 50], [100, 50, 50], [0, 50, 50]],
    "faces": {"6": "push"}}},
  {"command": "mesh.block", "params": {"body": "Water", "kind": "hex20", "divisions": [9, 1, 1],
    "corners": [[100, 0, 0], [1000, 0, 0], [1000, 50, 0], [100, 50, 0],
                [100, 0, 50], [1000, 0, 50], [1000, 50, 50], [100, 50, 50]],
    "faces": {"4": "far"}}},
  {"command": "model.set.create", "params": {"name": "Metal", "geometry": [{"body": "Metal"}]}},
  {"command": "model.set.create", "params": {"name": "Push", "geometry": [{"body": "Metal", "face": "push"}]}},
  {"command": "model.set.create", "params": {"name": "Far", "geometry": [{"body": "Water", "face": "far"}]}},
  {"command": "model.material.create", "params": {"name": "Alloy", "density": "2700 kg/m³",
    "elastic": {"type": "isotropic", "young": 70000, "poisson": 0}}},
  {"command": "model.section.create", "params": {"name": "block", "set": "Metal", "material": "Alloy", "kind": {"type": "solid"}}},
  {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement",
    "target": {"set": "Metal"}, "values": [null, 0, 0, null, null, null]}},
  {"command": "model.load.create", "params": {"name": "push", "type": "pressure", "set": "Push", "magnitude": "1000 Pa"}},
  {"command": "model.step.create", "params": {"name": "Shake",
    "procedure": {"type": "harmonic", "start_hz": 50, "stop_hz": 100, "points": 2},
    "boundary_conditions": ["guide"], "loads": ["push"]}},
  {"command": "solve.vibroacoustic", "params": {"sound_speed": "1482 m/s", "density": "998 kg/m³",
    "linings": [{"set": "Far", "resistance": 1}], "reference_pressure": "1e-6 Pa"}}
]
```

At these frequencies the block is a mass m = 270 kg/m² on the water's ρc, so its velocity is
P/(iωm + ρc): 0.67 mm/s at 100 Hz.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | a harmonic step | the only one | the sweep, and the structure's loads, phases, supports and damping ([Harmonic response](harmonic.md#the-step)) |
| `sound_speed` | above 0 | — | the speed of sound c in the fluid: 343 m/s in air and 1482 m/s in water at 20 °C |
| `density` | above 0 | — | the fluid's density ρ: 1.2 kg/m³ for air and 998 kg/m³ for water at 20 °C |
| `set` | a set of solid elements | the solid elements without a section | the fluid; none of its elements may be in a section |
| `moving` | rows of `set`, `velocity` | none | walls of the fluid with a given velocity along the normal, into the fluid: a source of sound |
| `linings` | rows of `set`, `resistance`, `reactance` | none | walls that absorb, by their specific impedance ([Acoustic response](acoustic-response.md#theory)) |
| `open` | sets of faces (or nodes) | none | where the pressure is zero, such as a free water surface |
| `nodes` | up to 1000 labels | none | nodes of either part whose response the reply gives |
| `reference_pressure` | above 0 | 20 µPa | the pressure at 0 dB; 1 µPa is the custom in water |
| `max_dofs`, `max_factor_entries`, `threads` | | | as for `solve.harmonic` |

The fluid and the structure touch where a face on the fluid's surface is also a whole face of one of
the structure's solid elements, or one of its shells. `wetted_area` in the reply is the area of those
faces: check it first, for parts whose meshes do not share nodes do not touch. The fluid's other
faces are rigid walls unless `moving`, `linings` or `open` names them. A face that touches the
structure cannot be in `moving` or `linings`.

Loads and boundary conditions act on the structure alone: in a set that has both, the fluid's
elements, faces and nodes are left out. One whose set has nothing of the structure is refused.

For each frequency the reply gives the largest `displacement` and its node (how far the point gets
from its place, whatever way it moves round), the `rms_pressure` (over time and over the fluid's
volume) and its `level`, the `peak` pressure amplitude and its node, the mean `power` that the loads
and the moving walls put in, what the structure's damping (`damped`) and each lining (`absorbed`) take
of it, and for each of the `nodes` the `amplitude` and `phase` of its `displacement` along X, Y and Z
and of its `pressure`, `null` for the part the node is not in. Phases are in degrees ahead of a load
of phase 0, and of a moving wall's velocity.

## Theory

Every quantity is the real part of its complex amplitude times e^{iωt}. The structure is that of
[harmonic response](harmonic.md) and the fluid that of [acoustic response](acoustic-response.md).
Where they touch, with n the normal out of the fluid,

```text
traction on the structure = p n
∂p/∂n = ρω² u·n
```

so that with A = ∫ N_uᵀ n N_p dS, H = ∫ ∇Nᵀ∇N dV, Q = ∫ NᵀN dV and S = ∫ NᵀN dS over a lining,

```text
(K(1 + iη) + iω(αM + βK + C) − ω²M) u − A p             = F
−ρω² Aᵀ u + (H − (ω/c)² Q + i(ω/c) Σ S/ζ) p              = iωρ Σ v ∫ N dS
```

Writing p = ω√(ρκ) q and dividing the second line by ω√(ρ/κ) makes the system symmetric. κ is the
ratio of the largest diagonal entries of K and H, which gives the two parts one size: stiffnesses
and pressures differ by many orders of magnitude otherwise. The system is factored once per
frequency and the solution refined; one that does not solve it to 1e-8 is refused.

**Power.** What the loads and moving walls put in equals what the damping and the linings take, in the
discrete solution too. That the two agree does not say the mesh is fine enough.

**Mesh size.** The fluid needs about ten nodes a wavelength for linear elements and far fewer for
quadratic ones, as for the [modes](acoustic-modes.md#theory), and the structure enough for its own
bending waves, which are often the shorter. The reply warns about the fluid only.

## Limitations

- A shell with the fluid on both sides is refused, because the pressure differs between its sides
  and a node has only one. Mesh such a wall with solid elements.
- The meshes must share nodes where they touch: a tie does not join a fluid to a structure.
- One fluid, at rest, that loses no sound itself. A free surface is `open`: its waves under gravity
  (sloshing) are left out.
- To end a fluid that goes on, a lining of resistance 1 is exact only for waves at right angles to it.
- The mass matrix is consistent, supports hold at zero (no base excitation), and a pressure the fluid
  has at rest does not stiffen the structure.
- The coupled natural frequencies are not found directly: sweep, and look for the peaks.
- Nothing is stored, so there is no contour of the result.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/acoustic.rs` | `VIBROACOUSTIC` spec, `run_vibroacoustic` |
| `crates/solver/src/vibroacoustic.rs` | `solve_vibroacoustic`, `VibroacousticInput`, `VibroacousticFrame`, `VibroacousticResult`; the coupled system |
| `crates/solver/src/acoustic.rs`, `acoustic_response.rs` | `Cavity`, the fluid's matrices; its walls and linings |
| `crates/fem/src/face.rs` | `normal_coupling`, ∫ N_a N_b n dA over a face |
| `crates/model/src/check.rs` | `Model::resolve_beside`, the structure without the fluid's elements |

## References

- O. C. Zienkiewicz, P. Bettess. Fluid-structure dynamic interaction and wave forces: an introduction to numerical treatment. *Int. J. Numer. Meth. Engng* 13(1):1–16, 1978.
- G. C. Everstine. Finite element formulations of structural acoustics problems. *Comput. Struct.* 65(3):307–321, 1997.
- A. D. Pierce. *Acoustics: An Introduction to Its Physical Principles and Applications*, 3rd ed. Springer, 2019.
