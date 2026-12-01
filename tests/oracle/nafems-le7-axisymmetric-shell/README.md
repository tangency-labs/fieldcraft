# NAFEMS LE7 axisymmetric cylinder/sphere under pressure (axisymmetric shell)

Our shell model of the published problem: a thin-walled vessel, a cylinder closed by a hemispherical
cap, of mid-surface radius 1 m and wall thickness 0.025 m, E = 210 GPa, ν = 0.3 (m, MN, MPa), under
an internal pressure of 1 MPa. x is the radius and y the axis. The meridian of two-node axisymmetric
shell elements runs on the mid-surface from F (y = 0) up the cylinder through E (y = 1.1136) and D
(y = 1.4034) to the junction C (y = 1.5), then round the cap about (0, 1.5) to the pole A (0, 2.5).
F is the vessel's plane of symmetry (symmetry plane y: axial displacement and rotation held), A the
pole (symmetry plane x: radial displacement and rotation held). The meridian goes up, so the
elements' normal points out of the vessel and their top is the outer surface; the internal pressure
pushes along the normal, a pressure of −1. The target is the axial stress σ_yy on the outer surface
at D, 0.0966 m below the junction, inside the bending boundary layer the cap's different stiffness
causes (decay length 1/β = √(R t)/(3(1 − ν²))^(1/4) = 0.123 m); far from it, at F, the wall is in
its membrane state, σ_z = p R/(2t) = 20 and σ_θ = p R/t = 40.

`nafems-le7` solves the same vessel with axisymmetric solid elements against ESRD's converged solid
value, 25.27; the NAFEMS target, 25.86, is the thin-shell solution this case checks.

## The mesh

About 200 elements per metre along the meridian (223, 58 and 19 in the three cylinder pieces, 314
round the cap), E and D nodes. The recipe was generated with this script
(`python3 le7shell.py 200 > recipe.json`):

```python
import json, math, sys

def le7(per_m):
    """NAFEMS LE7 as an axisymmetric shell (m, MN, MPa): x is the radius, y the axis. The
    mid-surface meridian runs from F (y = 0, the plane of symmetry) up the cylinder of radius 1
    through E (y = 1.1136) and D (y = 1.4034) to the junction C (y = 1.5), then round the
    hemispherical cap about (0, 1.5) to the pole A (0, 2.5); about per_m elements per metre."""
    along = lambda length: max(1, round(length * per_m))
    points = []
    cuts = [0.0, 1.1136, 1.4034, 1.5]  # F, E, D, C: E and D are nodes
    for y0, y1 in zip(cuts, cuts[1:]):
        n = along(y1 - y0)
        points += [[1.0, y0 + (y1 - y0) * i / n] for i in range(n)]
    n = along(math.pi / 2)
    for i in range(n + 1):
        phi = math.pi / 2 * i / n
        points.append([0.0 if i == n else math.cos(phi), 1.5 + math.sin(phi)])
    commands = []
    for i, p in enumerate(points):
        commands.append({"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [p[0], p[1], 0]}})
        if i > 0:
            commands.append({"command": "mesh.element.add", "params": {"label": i, "kind": "beam2", "nodes": [i, i + 1]}})
    last = len(points)
    elements = list(range(1, last))
    return commands + [
        {"command": "model.set.create", "params": {"name": "all", "elements": elements}},
        {"command": "model.set.create", "params": {"name": "wall", "edges": [{"element": e, "edge": 1} for e in elements]}},
        {"command": "model.set.create", "params": {"name": "F", "nodes": [1]}},
        {"command": "model.set.create", "params": {"name": "A", "nodes": [last]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}}},
        {"command": "model.section.create", "params": {"name": "vessel", "set": "all", "material": "Steel", "kind": {"type": "axisymmetric_shell", "thickness": 0.025}}},
        {"command": "model.boundary_condition.create", "params": {"name": "F", "type": "symmetry", "target": {"set": "F"}, "plane": "y"}},
        {"command": "model.boundary_condition.create", "params": {"name": "A", "type": "symmetry", "target": {"set": "A"}, "plane": "x"}},
        {"command": "model.load.create", "params": {"name": "pressure", "type": "pressure", "set": "wall", "magnitude": -1.0}},
        {"command": "model.step.create", "params": {"name": "Pressure", "procedure": {"type": "static"}, "boundary_conditions": ["F", "A"], "loads": ["pressure"]}},
        {"command": "solve.static", "params": {}, "id": "solve"},
    ]

per_m = int(sys.argv[1]) if len(sys.argv) > 1 else 100
print("[\n " + ",\n ".join(json.dumps(c) for c in le7(per_m)) + "\n]")
```

## Refinement

The listing above with the row's elements per metre, probed at D as the case does:

| per metre | σ_yy at D | against 25.86 |
|---|---|---|
| 50 | 25.766 | −0.36% |
| 100 | 25.796 | −0.25% |
| 200 (this case) | 25.804 | −0.22% |
| 400 | 25.805 | −0.21% |

The shell model converges to 25.805, 0.21% below the thin-shell target, within its 1%. What
separates this model from the thin-shell one is smaller than the terms either theory drops: the
transverse shear flexibility, (βt)²/(5(1 − ν)) = 1.2·10⁻² of the edge bending flexibility here, and
the thin-shell radius ratio t/2R = 1.25·10⁻².

`fixture.json` holds the 200-per-metre values: the mesh is the recipe's nodes, the same on every
platform.

## Running it

```sh
cargo xtask oracle --case nafems-le7-axisymmetric-shell
cargo xtask oracle --bless nafems-le7-axisymmetric-shell   # only after the case passes
```
