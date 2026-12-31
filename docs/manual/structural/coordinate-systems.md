# Coordinate systems

A named coordinate system is a set of right-handed axes placed in the model: **rectangular** (x, y,
z, the same everywhere) or **cylindrical** (r, θ, z about an axis). It is given by numbers, or taken
from a face of the design so that it follows a design change. Displacements and stresses can be read
along its axes: the hoop stress of a tube at any angle, the normal and shear stress in the plane of
a joint.

| | |
|---|---|
| **Commands** | `model.coordinate_system.create`, `.edit`, `.delete`; `model.rename` with `"kind": "coordinate_system"` |
| **Code** | `crates/model/src/coordinate_systems.rs` (definition and directions), `crates/engine/src/cmd/coordinate_system.rs` (commands, faces) |
| **Results** | `"axes"` of `results.contour`, `solve.probe`, `results.path` and `results.export.csv` (probe); `crates/engine/src/results/axes.rs` |
| **Verified by** | the unit tests in these files: Lamé's thick tube at every angle and its convergence, Mohr's circle, a model turned with its system |

## Synopsis

```json
[
  {"command": "model.coordinate_system.create", "params": {
    "name": "Tube", "type": "cylindrical", "origin": [0, 0, 0], "axis": [0, 0, 1]}},
  {"command": "model.coordinate_system.create", "params": {
    "name": "Bore", "type": "cylindrical", "face": {"body": "Hub", "face": "F3:side"}}},
  {"command": "results.contour", "params": {"step": "Load", "field": "stress_tt", "axes": "Tube"}},
  {"command": "solve.probe", "params": {"step": "Load", "set": "bore", "axes": "Tube"}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `type` | `rectangular`, `cylindrical` | required | The kind of axes |
| `origin` | point | the origin | On the axis; not used with `face` |
| `axis` | vector | Z | Axis 3 (z), of any length. With `face`, only which way along the face's axis is positive |
| `zero` | vector | the first of X, Y, Z farthest from the axis | Axis 1 (x) of a rectangular system, θ = 0 of a cylindrical one. Only its part perpendicular to the axis counts |
| `face` | body and face | none | A cylindrical face for a cylindrical system, a flat face for a rectangular one |

## Conventions

With a the unit axis and o the origin, the directions at a point p are

- rectangular: e₁ = `zero`, e₂ = a × e₁, e₃ = a;
- cylindrical: d = (p − o) − ((p − o) · a) a, e_r = d / |d|, e_θ = a × e_r, e_z = a.

- The r, θ, z directions at a point do not depend on `zero`. They are the radial, tangential and
  axial directions of a [cylindrical support](supports.md) about the same axis.
- On the axis of a cylindrical system, closer to it than 10⁻⁹ of the largest radius, there is no r
  and no θ.
- A system is fixed in space. It does not turn with the part.

## Systems taken from a face

The origin is a flat face's centre, or the point of a cylinder's axis at the face's mid-depth. A
flat face's axis is its outward normal. A cylinder's axis points along its largest component's
positive direction, unless `axis` says otherwise.

The system is placed again each time the design is opened or cut. If the face is gone, or is no
longer flat or cylindrical, opening the design says so and the system is refused by name until its
face is picked again.

## Results along the axes

| Global | Rectangular system | Cylindrical system |
|---|---|---|
| `displacement_x`, `_y`, `_z` | the same ids | `displacement_r`, `displacement_t`, `displacement_z` |
| `stress_xx`, `_yy`, `_zz` | the same ids | `stress_rr`, `stress_tt` (hoop), `stress_zz` |
| `stress_xy`, `_xz`, `_yz` | the same ids | `stress_rt`, `stress_rz`, `stress_tz` |

- The nodal value is turned at the node, v′ = R v and σ′ = R σ Rᵀ, with the directions at the
  node's undeformed position. Averaging between elements comes first, in global axes.
- Magnitudes, von Mises and principal stresses do not depend on the axes and are the same numbers.
- A node on the axis of a cylindrical system has no value: null in a probe, left out of a contour's
  range, a gap in a path. The replies count such nodes.
- `solve.probe` turns displacements, rotations, reactions, mode shapes, velocities, heat fluxes and
  stresses at the nodes. Element results (`elements`) keep their own axes. It also gives
  `principal_directions`, the unit vectors of the principal stresses; one that is not unique (two
  equal principal stresses) is null.
- Not read along named axes yet: harmonic amplitudes and phases, XY histories, stress
  linearisation, the VTU export.
- A shell's nodal stress is that of its top surface, as in the global contours.

## References

- S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.
