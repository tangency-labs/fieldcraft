# MacNeal–Harder curved beam, six beam3 elements

Our model of the published problem as a beam: the quarter ring of inner radius 4.12 and outer 4.32
(mean radius R = 4.22, depth 0.2 in the plane), thickness 0.1, E = 10⁷, ν = 0.25, clamped at one end,
as six `beam3` elements whose nodes lie on the mean circle (the profile `rectangle` with width 0.1
across the plane and height 0.2 in it, orientation along Z). A unit force at the free end, in the
plane across the beam (along Y) and out of the plane (along Z), each a separate step.

Targets (MacNeal & Harder 1985, Table 3): 0.08734 in the plane, 0.5022 out of it; MacNeal and Harder
grade an element A within 2 %.

The beam's own closed form, Castigliano on the linear Reissner beam (axial, shear and bending energy
in the plane; torsion, bending and shear out of it; Saint-Venant's torsion constant and Cowper's
shear coefficient of the rectangle), is 0.088601 in the plane and 0.500560 out of it: +1.44 % and
−0.33 % of the targets, which come from the solid ring. The element converges to the closed form at
fourth order (`a_quarter_circle_cantilever_converges_without_locking` in
`crates/solver/tests/beam3.rs`: 9·10⁻⁶ at eight elements, at R/h = 21 and at R/h = 1000 alike).

## Generator

The recipe is produced by this script (`python3 -I gen.py > recipe.json`):

```python
"""MacNeal-Harder curved beam as six beam3 elements (FieldCraft commands, numbers as given).

python3 -I gen.py > recipe.json
"""
import json
import math

N, R = 6, 4.22
cmds = []
for i in range(2 * N + 1):
    phi = 0.5 * math.pi * i / (2 * N)
    cmds.append({"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [R * math.cos(phi), R * math.sin(phi), 0.0]}})
for e in range(N):
    cmds.append({"command": "mesh.element.add", "params": {"label": e + 1, "kind": "beam3", "nodes": [2 * e + 1, 2 * e + 3, 2 * e + 2]}})
tip = 2 * N + 1
cmds += [
    {"command": "model.set.create", "params": {"name": "ring", "elements": list(range(1, N + 1))}},
    {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
    {"command": "model.set.create", "params": {"name": "tip", "nodes": [tip]}},
    {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1e7, "poisson": 0.25}}},
    {"command": "model.section.create", "params": {"name": "ring", "set": "ring", "material": "Mat", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 0.1, "height": 0.2}, "orientation": [0, 0, 1]}}},
    {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
    {"command": "model.load.create", "params": {"name": "in_plane", "type": "force", "target": {"set": "tip"}, "vector": [0, 1, 0]}},
    {"command": "model.load.create", "params": {"name": "out_of_plane", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, 1]}},
    {"command": "model.step.create", "params": {"name": "In_plane", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["in_plane"]}},
    {"command": "model.step.create", "params": {"name": "Out_of_plane", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["out_of_plane"]}},
    {"command": "solve.static", "params": {"step": "In_plane"}},
    {"command": "solve.probe", "params": {"step": "In_plane", "nodes": [tip]}, "id": "in_plane"},
    {"command": "solve.static", "params": {"step": "Out_of_plane"}},
    {"command": "solve.probe", "params": {"step": "Out_of_plane", "nodes": [tip]}, "id": "out_of_plane"},
]
print("[\n " + ",\n ".join(json.dumps(c) for c in cmds) + "\n]")
```

## Running it

```sh
cargo xtask oracle --case mh-curved-beam3
```
