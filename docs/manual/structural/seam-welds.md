# Seam welds

`interaction.weld.seam` welds an edge of a shell part to another sheet: a web to a flange, a
stiffener to a plate, the edge of a lap joint. The weld is a strip of shells as thick as its throat
between the edge and the sheet. The meshes need not match.

| | |
|---|---|
| **Commands** | `interaction.weld.seam`, `interaction.weld.delete`, `solve.probe` (the strip's section forces) |
| **Step procedure** | `"static"`, `"frequency"` |
| **Solver** | `crates/solver` (`constraints`, shells); CPU, f64 |
| **Method** | Shell elements with the weld's throat as their thickness, one of the ways to model welds in Hobbacher 2016, fastened by distributing couplings |
| **Verified by** | `crates/engine/src/cmd/seam.rs` (unit tests) |

## Synopsis

```json
[
  {"command": "interaction.weld.seam", "params": {
    "name": "S", "edge": "web foot", "sheet": "flange", "throat": 4, "material": "Steel"}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `name` | text | required | The weld's name, and the start of the names of what it makes, which must fit in 64 characters. |
| `edge` | set | required | The welded edge of the first sheet: nodes, geometry edges or element edges. |
| `sheet` | set | required | The other sheet: shells, or element faces of solids. |
| `throat` | length | required | The weld's throat; for a weld on both sides of the edge, both throats together. |
| `material` | material | required | The weld's material. |

A set of element edges is welded along those edges. A set of nodes is welded along the free sides of
tri3 and quad4 shells between them: sides that belong to one shell only. A seam has at most 1000
nodes.

Refused, with the model left as it was:

- an edge that touches the other sheet, which leaves the weld no height;
- a side at more than 45° to the sheet, which runs into it rather than along it;
- a side of a second-order shell, and a node whose closest face could be a curved second-order one.

## Output

The strip has one quad4 shell per side. It shares the edge's nodes and has a new node at the point of
the sheet closest to each. For each of these nodes *i*, counted from 1 in the order of the edge's node
labels, a weld `S` makes the reference point `S-i` with its distributing coupling, the set `S-i-face`
(the element faces it acts on) and the set `S-i-node` (the new node, with its kinematic coupling). The
strip's elements share the set and the section `S`.

The command reports the strip's elements, the seam's `length` and the least and greatest `gap` it
bridges. Check the gap: a node far from the sheet is still welded to it.

`solve.probe` with the strip's elements gives the weld's line forces in each element's axes (e₁ along
the seam, e₂ across it): `forces` holds N₁₁, N₂₂, N₁₂, M₁₁, M₂₂, M₁₂, Q₁, Q₂ per length. The force
across the weld is N₂₂, the shear along it N₁₂ and the moment about it M₂₂. `bottom` and `top` are the
stresses at the two sides of the throat.

## Theory

Between mid-surfaces the strip's height g is half the sheet's thickness for a T-joint and the mean of
the two thicknesses for a lap joint. A strip of throat a then has, per length, the stiffness E a / g
across the seam and E a³ / (12 g) in bending about it, for ν = 0. Each new node acts on the element
face it lies on and on those whose centroid is within the weld's leg of it, √2 a for a fillet with
equal legs. The distributing coupling gives the node the best rigid fit of the motion of those faces
and spreads its force and moment over them
([constraints and connectors](constraints-and-connectors.md)).

## Verification

A web of height h and thickness t on a rigid flange whose mesh does not match, with ν = 0, is a bar of
two parts in series. A pull F moves its top by F / (E w) (h / t + g / a), and a moment M about the
seam turns it by 12 M / (E w) (h / t³ + g / a³). Both hold to 10⁻⁶, and the strip carries F / w and
M / w per length.

## Limitations

- Solid parts are not welded along an edge yet: tie their faces with `interaction.tie`.
- The structural stress along a seam for fatigue assessment is not worked out yet.
- The element faces are listed by label: after a remesh, delete the weld and make it again.
- The stiffness of the sheet under the seam depends on the mesh size there, as for
  [spot welds](spot-welds.md).
- Explicit steps refuse couplings, and nonlinear static steps refuse shells, so both refuse a weld.
  LS-DYNA decks refuse it by name, as they do [bolts](bolts.md).

## Implementation

- `crates/engine/src/cmd/seam.rs`; `crates/engine/src/cmd/weld.rs`: the closest point of a sheet and
  the faces around it, shared with spot welds; `crates/engine/src/cmd/bolt.rs`: `fasten`.

## References

- A. F. Hobbacher, *Recommendations for Fatigue Design of Welded Joints and Components*, 2nd ed., IIW
  Collection, Springer 2016.
