# Bolts

`interaction.bolt` puts a bolt between two parts: a beam with the bolt's diameter and material,
whose ends are spread over the faces the head and the nut bear on. It is one command over
definitions [the solvers already have](constraints-and-connectors.md) (a beam element, two
reference points and four couplings), so each of them can be read, edited and written to a deck
on its own.

| | |
|---|---|
| **Commands** | `interaction.bolt`, `interaction.bolt.delete`, `solve.probe` (the bolt's forces) |
| **Step procedure** | `"static"`, `"frequency"` |
| **Solver** | `crates/solver` (`constraints`, beams); CPU, f64 |
| **Method** | The coupled bolt model of Kim, Yoon & Kang 2007, without pretension; Timoshenko beam; distributing and kinematic couplings eliminated by transformation |
| **Verified by** | `crates/engine/src/cmd/bolt.rs` (unit tests), `crates/decks/tests/lsdyna.rs` |

## Synopsis

```json
[
  {"command": "interaction.bolt", "params": {
    "name": "B1", "material": "Steel", "diameter": 10, "holes": "bore", "head_diameter": 18}},
  {"command": "interaction.bolt", "params": {
    "name": "B2", "material": "Steel", "diameter": 10, "head": "seat", "nut": "thread"}}
]
```

## Parameters

| Field | Value | Default | Meaning |
|---|---|---|---|
| `name` | text | required | The bolt's name, and the start of the names of what it makes. |
| `material` | material | required | The bolt's material. |
| `diameter` | length | required | The shank's diameter. |
| `holes` | geometry set | – | The cylindrical faces of the coaxial holes the bolt passes through. |
| `head_diameter`, `nut_diameter` | length | required with `holes`; the head's | The bearing diameters. |
| `flip` | true \| false | false | With `holes`, the head is at the end furthest along the axis' largest component; `true` puts it at the other end. |
| `head`, `nut` | face sets | – | The element faces the head and the nut bear on, instead of `holes`. |

**From holes.** The axis is that of the cylinders, which must be coaxial, and the bolt runs from
end to end of the holes' mesh. The head and the nut bear on the free faces of solid elements that
lie in those two planes, face away from the hole and have their centroid within the bearing radius.
The mesh does not follow the bearing circle, so the area found (`area`) differs from that of the
ring (`ring_area`); the reply gives both. The two sets made list element faces by label:
after a remesh, delete the bolt and make it again.

**From bearing faces.** The bolt runs between the area centroids of the two sets. This is the form
for chamfered and counterbored holes, and for a tapped hole, whose `nut` is the thread's
cylindrical face. When the sets are defined by geometry the couplings follow a remesh. The shank does not: its
nodes and the two points stay where the command put them. After a change of the design that moves
a bearing face (a thicker plate, say), the model check and the solvers warn that the bolt was left
behind, when a face's centroid is off its end by more than 1 % of the grip: delete the bolt and
make it again. Of faces listed by label only the distance along the shank counts, since those round a hole need
not be centred on it.

## Output

The command makes, for a bolt `B1`:

| Name | What it is |
|---|---|
| `B1` | the element set of the one `beam2` element, and its section |
| `B1-head`, `B1-nut` | the reference points, each with the distributing coupling of its bearing face |
| `B1-head-node`, `B1-nut-node` | the sets of the beam's end nodes, each with the kinematic coupling to its point |
| `B1-head-face`, `B1-nut-face` | the bearing faces, when they were found from holes |

It replies with the element's label. `solve.probe` with that element gives the section forces at
both ends (`ends`: N, V_y, V_z, T, M_y, M_z in the beam's axes), so the axial force, the shear
force √(V_y² + V_z²) and the bending moment √(M_y² + M_z²). The beam runs from the head to the nut
and its tension is positive.

`interaction.bolt.delete` removes all of it, and is refused while something else, such as a load
on one of the points, a set with the beam or one of its nodes, or a step that ends on a node's
displacement, still uses a part. The bearing sets found from holes go too, unless one
was renamed: both are then taken for the user's own and stay.

## Theory

The shank is a Timoshenko beam of length L between the bearing planes, with the stiffnesses
E A / L along it (A = π d² / 4) and G J / L about it, and with shear deformation in bending. Each
distributing coupling gives its reference point the best rigid fit of the bearing face's motion,
and spreads the point's force and moment over the face as the consistent loads of a uniform plus
linear traction ([constraints and connectors](constraints-and-connectors.md)): the face stays free
to deform. The beam's end follows the point in all six directions.

## Verification

- Two blocks joined by nothing but the bolt, pulled apart by F: the axial force is F, by
  equilibrium, and the distance between the two points grows by F L / (E A).
- The same blocks with the load F across the bolt at the head's face: the shear force is F all
  along the shank, the bending moment is 0 at the head and F L at the nut.
- Oracle case `bolted-blocks`: the two together, against Timoshenko beam theory.

## Limitations

- No pretension yet (`interaction.bolt.pretension`, #882).
- The clamped parts are not joined to each other by this command: give their faces a
  tie (`interaction.tie`) or contact. With neither, they can pass through each other.
- The compliance of the head, the nut and the engaged thread is not included, nor is contact
  between the shank and the hole.
- Bearing faces found from holes are those of solid elements.
- Nonlinear static steps refuse beams, and explicit steps refuse couplings, so both refuse a bolt.
  So do buckling steps (beams).
- LS-DYNA decks refuse a bolt by name: a reference point that a distributing coupling moves
  (`*CONSTRAINED_INTERPOLATION`) cannot also lead a nodal rigid body.

## Implementation

- `crates/engine/src/cmd/bolt.rs`: the two commands, the holes' axis and the bearing faces.
- `crates/solver/src/constraints.rs`: the couplings' rows and their elimination.

## References

- J. Kim, J.-C. Yoon, B.-S. Kang, *Finite element analysis and modeling of structure with bolted
  joints*, Applied Mathematical Modelling 31(5):895–911, 2007.
- G. H. K. Heirman, W. Desmet, *Interface reduction of flexible bodies for efficient modeling of body
  flexibility in multibody dynamics*, Multibody Syst. Dyn. 24(2):219–234, 2010.
