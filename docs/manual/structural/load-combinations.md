# Load combinations

A load combination is a named sum of linear static steps, each times a factor: what the part does
when dead weight, pressure and a side load act together, each with its own factor and sign. The
sum is formed from the steps' results without solving again, and every results command reads it
by its name like a step.

| | |
|---|---|
| **Commands** | `model.combination.create`, `model.combination.delete`; its name in `solve.probe`, `results.contour`, `results.reactions`, `results.linearize`, `results.path`, `results.export.vtu`, `results.export.csv` and the other results commands that take a solved step |
| **Step procedure** | `static` (linear), solved on the mesh |
| **Solver** | post-processing in `crates/solver/src/combine.rs` (the sum) and `crates/engine/src/combination.rs` (when it is formed) |
| **Method** | superposition (Timoshenko & Goodier 1970; Cook et al. 2002) |
| **Verified by** | `tests/oracle/combination-cantilever`, `crates/solver/tests/combine.rs`, `crates/engine/src/combination/tests.rs`, `crates/model/src/combinations.rs` |

## Synopsis

```json
[
  {"command": "solve.run", "params": {}},
  {"command": "model.combination.create", "params": {"name": "Lift_side_wind",
    "terms": [{"step": "Weight", "factor": 1.35}, {"step": "Wind", "factor": -1.5}],
    "note": "factors from the project's load list"}},
  {"command": "results.contour", "params": {"step": "Lift_side_wind", "field": "von_mises"}},
  {"command": "results.reactions", "params": {"step": "Lift_side_wind"}}
]
```

The factors are yours: FieldCraft ships none and generates no combinations from a design code.

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `name` | a name like every definition's: a letter, then letters, digits, `_` or `-` | — | steps and combinations share their names: a name either has is refused for the other |
| `terms` | 1 to 1000 of `{"step", "factor"}` | — | linear static steps, each listed once, and their factors, of either sign, up to 10⁹ |
| `note` | text, up to 1000 characters | none | where the factors come from |

`model.rename` of a step carries its combinations along; `model.step.delete` refuses a step a
combination uses, and `model.step.edit` refuses to make it nonlinear.

## Theory

In a linear static analysis K u = f, and strain, stress, section forces and reactions are linear
in u. Steps that hold the same degrees of freedom share the reduced matrix, so

```text
f = Σ αᵢ fᵢ   ⇒   u = Σ αᵢ uᵢ,   σ = Σ αᵢ σᵢ,   r = Σ αᵢ rᵢ
```

**What is added:** displacements, rotations, reactions, strain and stress tensors (at the
integration points, the elements' nodes and averaged at the nodes), shell and beam section
forces, a reference point's motion and reaction, and the applied loads. A prescribed displacement
is a load like the others and takes its step's factor.

**What is not:** the von Mises stress, the principal stresses and the safety factor are not linear
in the load. They are computed from the summed tensor. Taking the largest von Mises stress of
the steps instead (an envelope) can be on the unsafe side: where two loads pull the same fibre
their stresses add.

The sum is taken in the order of the terms, and a term with a factor of 0 adds nothing, so one step
with a factor of 1 gives that step's numbers bit for bit.

## Current and stale

The model keeps the terms only. The sum is formed when a command names the combination and
kept only while the display or the path plot shows it; neither the session nor a file holds a
second copy of the results. A combination is no input of a step: defining or deleting one leaves
every result current. It is stale as soon as one of its steps is, and current again when that
step is solved again or the edit is undone. `solve.probe`, `results.path`, `results.linearize` and
`results.export.vtu` refuse a stale one, naming the step.

## What is refused

Each refusal names the step and the reason and leaves the model as it was. Whether the steps may be
added is checked on the model when the combination is defined and when its sum is formed from current
results. A contour can still show a stale sum if the stored results pass the compatibility
checks. For beams, the checks compare node labels, beam labels, element kinds and local axes.
Moving an end node along the beam can change its length while all of these stay the same.
Solving just one step again can then leave a stale contour that adds results for the two
lengths. Solve all affected steps again before using the sum. Probing, path plots, stress
linearisation and VTU export still require current results.

| Refused | When |
|---|---|
| a step that is not linear static, or does not exist | when the combination is defined |
| steps that hold different degrees of freedom (the message names the node, the direction and the step that holds it) | when it is defined, and when it is formed from current results |
| a step with a temperature load, or an initial stress in the model: a thermal strain or an initial stress does not follow the load, and a factor would scale it unseen | when it is defined, and when it is formed from current results |
| a model with contact, whose response is not proportional to the load | when it is defined, and when it is formed from current results |
| a step without a result, solved on a grid (`solve.static.grid`), or with incompatible result data such as different node labels or beam axes | when it is read |

`model.check` warns about a combination whose steps can no longer be added. If every step has
a result and the sum cannot be formed, `view.restore` reports the reason in `warnings` and stops
waiting. If a result is missing, the view waits for it.

When the last missing result arrives, the view opens if the sum can be formed. If all results
are current but cannot be added, the view stops waiting. The solve reports the reason in
`warnings`, or in its error if a later step of `solve.run` fails. Correct the problem, solve the
steps and restore the view again.

If a stale result prevents the sum, the view waits until the solve finishes. A successful solve
that leaves the results incompatible reports the reason and stops waiting. If `solve.run` fails
while solving the stale step again, it reports the solve error alone and the view keeps waiting.
Once you fix and solve that step, the view can open automatically.

Supports are compared by the motion they hold, not by the values they give or by their type: a
cylindrical support about an axis along X that holds the axial direction only (radial and tangential
free) holds the same as a prescribed displacement in X at the same nodes. Directions
inclined to the axes must be the same in every step. The reference point of a generalized plane
strain section counts with its motion along Z and its rotations about X and Y. On the axis of an
axisymmetric model the solver holds the radial displacement (with twist the hoop displacement too)
in every step, so a support that holds it there as well makes no difference between two steps.

A pipe's wall stresses are in a step's result only when a pipe pressure acts on it. If some but
not all steps with a nonzero factor have pressure on that pipe, the combination omits its wall
stresses and `solve.probe` reports this in `warnings`. A step with a zero factor cannot trigger
this warning. The [fatigue](fatigue.md) assessment applies to individual steps only.

## Saved views and renders

A saved view keeps the result type and, for a combination, its steps and factors in order.
Reusing a step name for a combination, or replacing a combination with a different sum, makes
`view.restore` warn and leave the results display alone. A render also checks any explicit
step override. Export stops before writing pictures if either target has changed. Check the
new definition and save the view or render again if you want to use it.

## Verification

| Case | Reference | Result |
|---|---|---|
| Bar 200 × 20 × 20 mm, 1000 N along and 100 N across: combination against both loads in one step | the direct solution | equal to 10⁻¹⁰, von Mises 12.418 MPa at (50, 0, 0) mm; the larger of the two steps is 9.925 MPa |
| Cantilever of solids, axial and two transverse end loads, factors of both signs: σₓ at mid-span | N/A + M_y z/I_y − M_z y/I_z (Timoshenko & Goodier 1970) | within 0.01 % of the largest stress |
| Cantilever of one three-node beam, the same loads: tip deflection, root forces and moments | Timoshenko beam (Cook et al. 2002) | equal to 10⁻⁹ |
| Cantilever of solids in two steps, an end force with axial force and bending about both axes and a distributed load, factors of both signs (`combination-cantilever`): σₓ and von Mises stress at mid-span corners off both neutral axes, tip displacements | N/A + M_y z/I_y − M_z y/I_z and the Timoshenko beam (Timoshenko & Gere) | within 0.06 % for 1.5 and −0.8 times the steps, 0.6 % for −0.5 and 2 times |
| Generalized plane strain, the bounding planes moved apart and turned in one step, a pressure in the other, every field | the direct solution | equal to 10⁻¹⁰ |
| Solids with a distributing coupling, shells, beams and a pipe under pressure, every field | the direct solution | equal to 10⁻¹⁰ |
| Reactions of a combination | the sum of the factored loads | equal to 10⁻¹⁰ |
| One step with factor 1; every factor 0 | the step; zero | bit for bit |

## References

- S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970 (the
  principle of superposition).
- S. P. Timoshenko, J. M. Gere, *Mechanics of Materials* (bending about both axes with an axial
  force; deflection with shear deformation).
- R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element
  Analysis*, 4th ed., Wiley, 2002.
