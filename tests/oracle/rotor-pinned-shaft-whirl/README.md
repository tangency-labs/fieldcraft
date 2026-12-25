# Uniform shaft on pins at 30 000 rpm: forward and backward whirl

A steel shaft (E = 210 GPa, ν = 0.3, ρ = 7850 kg/m³) 1 m long and 50 mm in diameter on pins, turning
at 30 000 rpm (3141.59 rad/s): 24 `beam2` elements.

With the deflection W sin kx and the tilt Θ cos kx, k = nπ/L, the Timoshenko shaft with the
gyroscopic moment 2ρI Ω per unit length whirls at the roots ω of

(κGA k² − ρA ω²)(EI k² + κGA − ρI ω² ± 2ρI Ω ω) = (κGA k)²,

+ for forward whirl (with the spin) and − for backward: Timoshenko's 1921 equation with the
gyroscopic term added. The lowest root for n = 1 and 2 each way, solved by bisection, is the
reference: 100.4894 and 102.0153 Hz, 398.4559 and 404.3731 Hz. At rest each pair is one frequency.

## Generator

The recipe is produced by this script (`python3 -I gen.py > recipe.json`):

```python
"""A uniform round shaft on pins turning at 30 000 rpm, 24 beam2 elements.

python3 -I gen.py > recipe.json
"""
import json

N, L = 24, 1.0
cmds = [{"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}}]
cmds += [{"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [L * i / N, 0.0, 0.0]}} for i in range(N + 1)]
cmds += [{"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": [e, e + 1]}} for e in range(1, N + 1)]
cmds += [
    {"command": "model.set.create", "params": {"name": "shaft", "nodes": list(range(1, N + 2)), "elements": list(range(1, N + 1))}},
    {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000000000.0, "poisson": 0.3}, "density": 7850.0}},
    {"command": "model.section.create", "params": {"name": "shaft", "set": "shaft", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "circle", "radius": 0.025}, "orientation": [0, 0, 1]}}},
    {"command": "model.set.create", "params": {"name": "left", "nodes": [1]}},
    {"command": "model.boundary_condition.create", "params": {"name": "left", "type": "displacement", "target": {"set": "left"}, "values": [0, 0, 0, 0, None, None]}},
    {"command": "model.set.create", "params": {"name": "right", "nodes": [25]}},
    {"command": "model.boundary_condition.create", "params": {"name": "right", "type": "displacement", "target": {"set": "right"}, "values": [None, 0, 0, None, None, None]}},
    {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 4}, "boundary_conditions": ["left", "right"], "loads": []}},
    {"command": "solve.rotor", "params": {"step": "Modes", "rotating": "shaft", "axis": {"point": [0, 0, 0], "direction": [1, 0, 0]}, "speeds": {"from": 0, "to": 3141.5926535897934, "count": 1}, "modes": 4}, "id": "rotor"},
]
print("[\n " + ",\n ".join(json.dumps(c) for c in cmds) + "\n]")
```

## Running it

```sh
cargo xtask oracle --case rotor-pinned-shaft-whirl
```
