# Spot welds

`interaction.weld` joins two sheets by spot welds at the points given. Each spot is a beam of the
nugget's diameter across the gap between the sheets, its ends spread over the element faces under
the nugget. The sheets' meshes need not match, and no node is needed at a spot.

| | |
|---|---|
| **Commands** | `interaction.weld`, `interaction.weld.delete`, `solve.probe` (each spot's forces) |
| **Step procedure** | `"static"`, `"frequency"` |
| **Solver** | `crates/solver` (`constraints`, beams); CPU, f64 |
| **Method** | A Timoshenko beam per nugget between distributing couplings, one of the spot weld models reviewed by Palmonella, Friswell, Mottershead & Lees 2005 |
| **Verified by** | `crates/engine/src/cmd/weld.rs` (unit tests) |

## Synopsis

```json
[
  {"command": "interaction.weld", "params": {
    "name": "W", "first": "lower", "second": "upper",
    "points": [[20, 10, 0], [60, 10, 0]], "diameter": 5, "material": "Steel"}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `name` | text | required | The weld's name, and the start of the names of what it makes, which must fit in 64 characters. |
| `first`, `second` | sets | required | The two sheets: shells, or element faces of solids. |
| `points` | list of [x, y, z] | required | A point near each spot, at most 1000. |
| `diameter` | length | required | The nugget's diameter. |
| `material` | material | required | The weld's material. |

A spot starts at the point of `first` closest to its position and ends at the point of `second`
closest to that. A position further from the first sheet than the gap between the sheets and the
diameter together is refused. Each end acts on the element face it lies on and on those whose
centroid is within the nugget's radius of it, so on a mesh coarser than the nugget it acts on one
element. A face with straight sides is met on the
bilinear surface of its corners, warped or not, at the closest point of all of it. Where a curved
second-order face could be the closest, the weld is refused, as it is on a set with a concave face
or with the elements of a 2D model (plane stress, plane strain, axisymmetric).

## Output

For each spot *i*, counted from 1, a weld `W` makes the reference points `W-i-first` and
`W-i-second` with their distributing couplings, and the sets `W-i-first-face`, `W-i-second-face`
(the element faces) and `W-i-first-node`, `W-i-second-node` (the beam's end nodes, each with its
kinematic coupling). The beams share the element set and the section `W`, whose
orientation is the global axis furthest from every spot. A spot within about 25° of that axis has an
orientation of its own, which an Abaqus deck refuses.

The command reports each spot's element label, its two ends and its length. `solve.probe` with
those labels gives the section forces at both ends of each spot (`ends`: N, V_y, V_z, T, M_y, M_z
in the beam's axes).

## Theory

A nugget of diameter d and length L, the gap between the sheets' meshes, is a Timoshenko beam with
the axial stiffness E π d² / (4 L). Between shell mid-surfaces L is the mean of the two
thicknesses, for sheets in contact. Each distributing coupling gives its point the best rigid fit
of the motion of the faces under the nugget and spreads the point's force and moment over them
([constraints and connectors](constraints-and-connectors.md)).

## Verification

- A sheet held by one spot at its centre: under a pull F the spot carries the axial force F and
  nothing else; under a shear F, the shear F and the bending moment F L at the other sheet.
- Two spots share a pull: their axial forces add up to it.
- Oracle case `spot-welded-sheets`: the two together, against Timoshenko beam theory.

## Limitations

- For a weld along an edge see [seam welds](seam-welds.md).
- Sheets modelled as solids that touch leave the weld no length: such spots are refused; tie the
  faces with `interaction.tie`.
- The element faces are listed by label: after a remesh, delete the weld and make it again.
- The stiffness of the sheets around the spot depends on the mesh size there, as it does for every
  point connection on a shell mesh.
- Nonlinear static and buckling steps refuse beams, and explicit steps refuse couplings, so all
  three refuse a weld. LS-DYNA decks refuse it by name, as they do [bolts](bolts.md).

## Implementation

- `crates/engine/src/cmd/weld.rs`: the two commands; `crates/engine/src/cmd/bolt.rs`: `fasten`,
  the points and couplings of a beam's end, shared with bolts.

## References

- S. Palmonella, M. I. Friswell, J. E. Mottershead, A. W. Lees, *Finite element models of spot welds
  in structural dynamics: review and updating*, Computers & Structures 83(8–9):648–661, 2005.
