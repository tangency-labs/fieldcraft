# Scordelis–Lo roof with curved six-node (MITC6-a) shell elements

The model, supports, load and reference of `scordelis-lo-roof-shell`, with 16 × 16 cells of two tri6 elements each
whose mid-side nodes are on the cylinder in place of its flat quad4 elements: the membrane and
bending of a curved shell in one problem. The measured node is the middle of the free edge.

`mesh.block` meshes planar surfaces only, so the recipe writes the nodes and elements one by one.
Corners run counter-clockwise seen from outside. It was generated with this script:

```python
import json, math

def roof(kind, n):
    commands, label = [], {}
    # Half steps: corners have both counts even, mid-side nodes one odd, a pair of triangles' diagonal both odd.
    for j in range(2 * n + 1):
        for i in range(2 * n + 1):
            if kind == "quad8" and i % 2 and j % 2:
                continue
            label[i, j] = len(label) + 1
            x, phi = 25.0 * i / (2 * n), math.radians(40.0) * j / (2 * n)
            commands.append({"command": "mesh.node.add",
                             "params": {"label": label[i, j], "xyz": [x, 25.0 * math.sin(phi), 25.0 * math.cos(phi)]}})
    count = 0
    for j in range(0, 2 * n, 2):
        for i in range(0, 2 * n, 2):
            a, b, c, d = (i, j), (i + 2, j), (i + 2, j + 2), (i, j + 2)
            for corners in ([[a, b, c, d]] if kind == "quad8" else [[a, b, c], [a, c, d]]):
                sides = zip(corners, corners[1:] + corners[:1])
                nodes = corners + [((p[0] + q[0]) // 2, (p[1] + q[1]) // 2) for p, q in sides]
                count += 1
                commands.append({"command": "mesh.element.add",
                                 "params": {"label": count, "kind": kind, "nodes": [label[p] for p in nodes]}})
    on = lambda which: [l for p, l in label.items() if which(*p)]
    return commands + [
        {"command": "model.set.create", "params": {"name": "shell", "elements": list(range(1, count + 1))}},
        {"command": "model.set.create", "params": {"name": "diaphragm", "nodes": on(lambda i, j: i == 2 * n)}},
        {"command": "model.set.create", "params": {"name": "midspan", "nodes": on(lambda i, j: i == 0)}},
        {"command": "model.set.create", "params": {"name": "crown", "nodes": on(lambda i, j: j == 0)}},
        {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 4.32e8, "poisson": 0.0}}},
        {"command": "model.section.create", "params": {"name": "shell", "set": "shell", "material": "Mat", "kind": {"type": "shell", "thickness": 0.25}}},
        {"command": "model.boundary_condition.create", "params": {"name": "diaphragm", "type": "displacement", "target": {"set": "diaphragm"}, "values": [None, 0, 0, 0, None, None]}},
        {"command": "model.boundary_condition.create", "params": {"name": "midspan", "type": "symmetry", "target": {"set": "midspan"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "crown", "type": "symmetry", "target": {"set": "crown"}, "plane": "y"}},
        {"command": "model.load.create", "params": {"name": "weight", "type": "body_force", "set": "shell", "vector": [0, 0, -360.0]}},
        {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["diaphragm", "midspan", "crown"], "loads": ["weight"]}},
        {"command": "solve.static", "params": {}, "id": "solve"},
    ]

print("[\n " + ",\n ".join(json.dumps(c) for c in roof("tri6", 16)) + "\n]")
```

## Tolerance

2 %, the grading of the sibling cases: MacNeal and Harder's for a thin-shell element on a coarse
mesh.

## Running it

```sh
cargo xtask oracle --case scordelis-lo-roof-tri6
cargo xtask oracle --bless scordelis-lo-roof-tri6   # only after the case passes
```
