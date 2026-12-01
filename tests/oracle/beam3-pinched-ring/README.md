# A pinched ring, beam3

A ring of mean radius R = 100 mm, a 10 × 20 mm rectangle (20 mm deep in the plane), steel
E = 210 000 MPa, ν = 0.3, pinched by two opposite forces P = 1000 N along a diameter. One quarter,
four `beam3` elements on the circle, with symmetry: at the side (on the X axis) Uy and the rotation
about Z held, at the loaded point (on the Y axis) Ux and the rotation about Z held, P/2 there; the
out-of-plane unknowns are held at both.

Reference (Castigliano, the moment at the symmetry section from zero rotation there):
Δ = P R³/(E I) (π/4 − 2/π) + P R π/4 (1/(E A) + 1/(G A_s)) = 0.113862 mm, so the loaded point moves
by −Δ/2 = −0.0569312 mm. Bending is 93 % of it; axial and shear the rest.

Four elements are −2.1·10⁻⁴ from it; the error is fourth order (−3.3·10⁻³, −2.1·10⁻⁴, −1.3·10⁻⁵ at
2, 4 and 8 elements, `a_pinched_ring_converges_to_castigliano`).

## Generator

The recipe is produced by this script (`python3 -I gen.py > recipe.json`):

```python
"""A ring pinched by two opposite forces, one quarter of four beam3 elements with symmetry.

python3 -I gen.py > recipe.json
"""
import json
import math

N, R, P = 4, 100.0, 1000.0
cmds = []
for i in range(2 * N + 1):
    phi = 0.5 * math.pi * i / (2 * N)
    cmds.append({"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [R * math.cos(phi), R * math.sin(phi), 0.0]}})
for e in range(N):
    cmds.append({"command": "mesh.element.add", "params": {"label": e + 1, "kind": "beam3", "nodes": [2 * e + 1, 2 * e + 3, 2 * e + 2]}})
top = 2 * N + 1
cmds += [
    {"command": "model.set.create", "params": {"name": "ring", "elements": list(range(1, N + 1))}},
    {"command": "model.set.create", "params": {"name": "side", "nodes": [1]}},
    {"command": "model.set.create", "params": {"name": "top", "nodes": [top]}},
    {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}}},
    {"command": "model.section.create", "params": {"name": "ring", "set": "ring", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 10.0, "height": 20.0}, "orientation": [0, 0, 1]}}},
    {"command": "model.boundary_condition.create", "params": {"name": "side", "type": "displacement", "target": {"set": "side"}, "values": [None, 0, 0, 0, 0, 0]}},
    {"command": "model.boundary_condition.create", "params": {"name": "top", "type": "displacement", "target": {"set": "top"}, "values": [0, None, 0, 0, 0, 0]}},
    {"command": "model.load.create", "params": {"name": "pinch", "type": "force", "target": {"set": "top"}, "vector": [0, -P / 2, 0]}},
    {"command": "model.step.create", "params": {"name": "Pinch", "procedure": {"type": "static"}, "boundary_conditions": ["side", "top"], "loads": ["pinch"]}},
    {"command": "solve.static", "params": {"step": "Pinch"}},
    {"command": "solve.probe", "params": {"step": "Pinch", "nodes": [top, 1]}, "id": "pinch"},
]
print("[\n " + ",\n ".join(json.dumps(c) for c in cmds) + "\n]")
```

## Running it

```sh
cargo xtask oracle --case beam3-pinched-ring
```
