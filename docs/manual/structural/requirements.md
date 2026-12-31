# Requirements and margins

A requirement is a limit the part has to keep: "at most 0.5 mm at the tip", "a safety factor of at
least 1.5 against yield", "first natural frequency above 60 Hz". It is stored with the model and
evaluated against every solved load case, so after a design change the list says what still holds.

| | |
|---|---|
| **Commands** | `model.requirement.create`, `.edit`, `.delete`; `results.requirements`; `model.rename` with `"kind": "requirement"` |
| **Code** | `crates/model/src/design_requirements.rs` (factor, margin), `crates/engine/src/cmd/design_requirement.rs` (evaluation) |
| **Verified by** | the unit tests in both: each case of the table below on, inside and outside its limit; a cantilever against limits either side of its deflection; a load path whose worst state is not its last; changed, deleted and incomplete models |

FieldCraft compares numbers with the limits you give. It ships no limits and does not certify a part.

## Synopsis

```json
[
  {"command": "model.requirement.create", "params": {
    "name": "R4", "quantity": {"type": "field", "field": "displacement", "set": "tip", "take": "max"},
    "bound": "max", "limit": "0.5 mm", "steps": ["Lift"], "source": "drawing 4711, note 7"}},
  {"command": "model.requirement.create", "params": {
    "name": "R5", "quantity": {"type": "field", "field": "von_mises", "set": "fillet", "take": "max"},
    "bound": "max", "limit": "250 MPa", "factor": 1.5}},
  {"command": "model.requirement.create", "params": {
    "name": "R6", "quantity": {"type": "frequency", "mode": 1}, "bound": "min", "limit": "60 Hz"}},
  {"command": "results.requirements", "params": {}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `quantity` | `field`: a `results.contour` id, `take` `max` or `min`, `set` | every node | The largest or smallest nodal value |
| | `reaction`: `set`, `part` (`force`, `fx`, `fy`, `fz`, `moment`, `mx`, `my`, `mz`), `about` | the origin | The support reaction summed over the set, with the moments of beam and shell nodes. A set no support acts on is not evaluated; supports at reference points and springs to the ground are not counted |
| | `frequency` or `buckling`: `mode` | | The natural frequency or the load factor of a mode, from 1 |
| `bound` | `max`, `min` | required | The value is at most, or at least, the limit |
| `limit` | number | required | In the display unit of the quantity, or with its own |
| `factor` | number above 0 | 1 | Makes the requirement harder. None for a temperature |
| `steps` | step names | every step that can give the quantity | The load cases it holds for; steps made later are included |
| `source` | text | none | Where the limit comes from |

## Factor and margin

With the value v, the limit L and the factor f:

| | Met | Margin |
|---|---|---|
| Upper limit, L > 0 | f v ≤ L | L / (f v) − 1 for v > 0, else none |
| Upper limit, L < 0 | v ≤ f L | v / (f L) − 1 |
| Lower limit, L > 0 | v ≥ f L | v / (f L) − 1 |
| Lower limit, L < 0 | f v ≥ L | L / (f v) − 1 for v < 0, else none |
| L = 0 | v ≤ 0 or v ≥ 0 | none |

A margin of 0 is exactly met. The first row is the margin of safety of NASA-STD-5020B. Whether a
requirement is met is decided by the comparison, never by the margin. A temperature has no margin:
its ratio would depend on the unit's zero.

## Status

| Status | Meaning |
|---|---|
| `met` | A current result keeps the limit |
| `not_met` | A current result exceeds it |
| `not_evaluated` | No answer, with the `reason`: the step is missing, not solved, or changed since it was solved; the field is not in the result; a material value is missing; no node of the set has a value |

- `all_met` is true only when there is a row and every row is met.
- A step with saved frames is judged by its worst saved state, and the row names the `frame`. What
  happened between saved frames is not seen, and frames that did not keep the field are counted.
- Each row says where the value is (`node`, `xyz`), how many nodes were read, and the warnings of
  the solve. `record` names FieldCraft's version, the design file with its SHA-256 and the mesh.
- A stress, and a safety factor or fatigue value made from it, is read as `results.contour` shows
  it: the elements' stress tensors are averaged at the node first, across materials too, and the
  von Mises stress is taken from that average ([stress recovery](linear-static.md#algorithm)). The order can
  change the answer. Two elements at +100 and −100 MPa give 0 at their shared nodes, while each has
  a von Mises stress of 100 MPa. Such a row carries `averaged`. A check against the elements' own
  stresses is not covered yet; a set that ends at a material interface still reads the average on it.
- The nodal stress of a shell is that of its top surface. A limit it would meet is `met` only when the
  shells' own corners meet it too, on both surfaces and not averaged; else the row is `not_evaluated` and
  its reason gives both numbers. Fatigue values of shells are not evaluated.
- A peak at a singular corner grows with every finer mesh. Give the requirement a set that leaves
  such places out.
- A set that a requirement uses cannot be deleted. A deleted step can: the requirement stays and is
  not evaluated.
- Mass and combinations of load cases are not covered yet.

## References

- NASA-STD-5020B, *Requirements for Threaded Fastening Systems in Spaceflight Hardware*, 2021.
