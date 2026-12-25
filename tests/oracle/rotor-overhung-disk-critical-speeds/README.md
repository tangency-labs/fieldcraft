# Overhung disk: critical speeds

A rigid disk (10 kg, I_p = 0.1125 kg m², I_d = 0.05652 kg m²) on the end of a clamped steel shaft
300 mm long and 30 mm in diameter (E = 210 GPa, ν = 0.3): four `beam2` elements of density
1 kg/m³, so the shaft's mass is 2·10⁻⁵ of the disk's. The end does not twist.

The shaft's end has the flexibility f₁₁ = L³/3EI + L/κGA, f₁₂ = L²/2EI, f₂₂ = L/EI (a cantilever that
bends and shears); its inverse is the stiffness k₁₁, k₁₂, k₂₂. The disk whirls at the roots of

(k₁₁ − m ω²)(k₂₂ − I_d ω² ± I_p Ω ω) − k₁₂² = 0,

+ for forward whirl. A critical speed is a root with ω = Ω. Below 12 000 rpm there are three:
2398.14 (backward), 3112.15 (forward) and 9298.15 rpm (backward), solved by bisection.

## Generator

The recipe is produced by this script (`python3 -I gen.py > recipe.json`):

```python
"""A disk on the end of a clamped round shaft, 4 beam2 elements.

python3 -I gen.py > recipe.json
"""
import json

N, L = 4, 0.3
cmds = [{"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}}]
cmds += [{"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [L * i / N, 0.0, 0.0]}} for i in range(N + 1)]
cmds += [{"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": [e, e + 1]}} for e in range(1, N + 1)]
cmds += [
    {"command": "model.set.create", "params": {"name": "shaft", "nodes": list(range(1, N + 2)), "elements": list(range(1, N + 1))}},
    {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000000000.0, "poisson": 0.3}, "density": 1.0}},
    {"command": "model.section.create", "params": {"name": "shaft", "set": "shaft", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "circle", "radius": 0.015}, "orientation": [0, 0, 1]}}},
    {"command": "model.set.create", "params": {"name": "clamp", "nodes": [1]}},
    {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "displacement", "target": {"set": "clamp"}, "values": [0, 0, 0, 0, 0, 0]}},
    {"command": "model.set.create", "params": {"name": "end", "nodes": [5]}},
    {"command": "model.boundary_condition.create", "params": {"name": "end", "type": "displacement", "target": {"set": "end"}, "values": [None, None, None, 0, None, None]}},
    {"command": "model.mass.create", "params": {"name": "disk", "target": {"set": "end"}, "mass": 10.0, "inertia": [0.1125, 0.05652, 0.05652, 0.0, 0.0, 0.0]}},
    {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 4}, "boundary_conditions": ["clamp", "end"], "loads": []}},
    {"command": "solve.rotor", "params": {"step": "Modes", "rotating": "shaft", "axis": {"point": [0, 0, 0], "direction": [1, 0, 0]}, "speeds": {"from": 0, "to": 1256.6370614359173, "count": 25}, "modes": 5, "basis": 5, "orders": [1]}, "id": "rotor"},
]
print("[\n " + ",\n ".join(json.dumps(c) for c in cmds) + "\n]")
```

## Running it

```sh
cargo xtask oracle --case rotor-overhung-disk-critical-speeds
```
