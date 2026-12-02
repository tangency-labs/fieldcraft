# Simply supported stocky beam, beam3: Timoshenko frequencies

A beam of length L = 500 mm, a 50 × 100 mm rectangle (100 mm deep in the bending plane, L/h = 5),
steel E = 210 000 MPa, ν = 0.3, ρ = 7.85·10⁻⁹ t/mm³; eight `beam3` elements, pinned at both ends
(translations held, the rotation about Z free) and kept in the XY plane (Ux, Uz and the rotations
about X and Y held at every node: bending alone).

Reference: the lower root of Timoshenko's frequency equation for the mode sin(mπx/L) (Timoshenko
1921), 882.271, 3065.03 and 5864.61 Hz for m = 1, 2, 3. Shear and rotary inertia matter here: the
Euler–Bernoulli frequencies are 6 %, 22 % and 44 % higher (938.1, 3752.5 and 8443.2 Hz).

Eight elements are 4.5·10⁻⁵, 6.1·10⁻⁴ and 2.5·10⁻³ above; the consistent mass converges from above
at fourth order (`simply_supported_frequencies_converge_to_timoshenko_beam_theory`).

## Generator

The recipe is produced by this script (`python3 -I gen.py > recipe.json`):

```python
"""A simply supported stocky beam (L/h = 5) of eight beam3 elements bending in the XY plane.

python3 -I gen.py > recipe.json
"""
import json

N, L = 8, 500.0
cmds = []
for i in range(2 * N + 1):
    cmds.append({"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [L * i / (2 * N), 0.0, 0.0]}})
for e in range(N):
    cmds.append({"command": "mesh.element.add", "params": {"label": e + 1, "kind": "beam3", "nodes": [2 * e + 1, 2 * e + 3, 2 * e + 2]}})
cmds += [
    {"command": "model.set.create", "params": {"name": "beam", "elements": list(range(1, N + 1))}},
    {"command": "model.set.create", "params": {"name": "all", "nodes": list(range(1, 2 * N + 2))}},
    {"command": "model.set.create", "params": {"name": "ends", "nodes": [1, 2 * N + 1]}},
    {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}, "density": 7.85e-9}},
    {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 50.0, "height": 100.0}, "orientation": [0, 0, 1]}}},
    {"command": "model.boundary_condition.create", "params": {"name": "plane", "type": "displacement", "target": {"set": "all"}, "values": [0, None, 0, 0, 0, None]}},
    {"command": "model.boundary_condition.create", "params": {"name": "pins", "type": "displacement", "target": {"set": "ends"}, "values": [0, 0, 0, 0, 0, None]}},
    {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 3}, "boundary_conditions": ["plane", "pins"], "loads": []}},
    {"command": "solve.frequency", "params": {"step": "Modes"}, "id": "modes"},
]
print("[\n " + ",\n ".join(json.dumps(c) for c in cmds) + "\n]")
```

## Running it

```sh
cargo xtask oracle --case beam3-timoshenko-frequencies
```
