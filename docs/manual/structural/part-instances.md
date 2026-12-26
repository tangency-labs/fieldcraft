# Part instances and patterns

An assembly is made of part instances: the occurrences of a SolidCraft design or the placed
components of a STEP assembly. `assembly.instance` lists them, `assembly.instance.set` makes a set
of one's bodies, and `assembly.instance.pattern` repeats one in a row or about an axis: the bolts
of a flange, the ribs of a panel, the magnets of a rotor.

## Patterns

```json
[
  {"command": "assembly.instance.pattern", "params": {
    "name": "Ribs", "instance": "Rib:1", "count": 5,
    "pattern": {"type": "linear", "direction": [1, 0, 0], "spacing": 40}}},
  {"command": "assembly.instance.pattern", "params": {
    "name": "Bolts", "instance": "Bolt:1", "count": 8,
    "pattern": {"type": "circular", "point": [0, 0, 0], "axis": [0, 0, 1], "angle": 360}}}
]
```

| Parameter | Meaning |
|---|---|
| `name` | The pattern's name; the copies carry it. |
| `instance` | The instance to repeat, by id, hierarchical path or unique display name. A sub-assembly is repeated with everything in it. |
| `count` | How many there are in all, the original included: 2 to 1000. |
| `direction`, `spacing` | Linear: copy k (the original is 1) is moved by (k − 1) × `spacing` along `direction`, a vector of any length. A negative spacing goes the other way. |
| `point`, `axis`, `angle` | Circular: the copies are turned right-handed about `axis` through `point`. |

The angle between neighbours depends on whether the circle closes:

- the full circle (`angle` 360 or −360, the default) is divided by `count`, since a copy at 360°
  would lie on the original;
- a smaller `angle` is the one from the original to the last copy, divided by `count` − 1.

Copy k is placed by one motion from the original, not by k − 1 motions in turn, so round-off does
not build up along the pattern. The rotation is Rodrigues' formula (Rodrigues 1840),
R = cos θ I + sin θ [u]× + (1 − cos θ) u uᵀ.

## What a copy is

The copies are instances and bodies of their own, listed, meshed, sectioned and solved like any
other. Copy k of body `B` in pattern `Bolts` is `B (Bolts:k)`, its cell `B/a` is
`B (Bolts:k)/a`, and the copy of instance id `3` is `3@Bolts:k`.

The model keeps the pattern, not the copies: they are made again whenever the design is opened or
cut, after its partitions, midsurfaces, face merges and face splits. So a partition of the
original cuts its copies too, and a partition cannot name a copy alone.

What the original has when the pattern is made is copied once:

- **Mesh**: its elements, nodes and geometry tags, under fresh labels in the original's order.
  Copies are not joined to each other or to other parts: tie them or put them in contact.
  Meshing the original again leaves the copies' meshes as they are.
- **Sections**: each section on the original is assigned to the copies as section
  `<section>_<pattern>` on set `<set>_<pattern>`. The orientation of a turned beam element turns
  with it.

Loads, boundary conditions, contact, ties and other sets are not copied.

## Refused

- A copy that would lie on another body: the same volume, area and centroid. This includes
  turning a part about an axis through its own centroid, and making the same pattern twice.
- Turning a part whose section has an orthotropic material, since material axes are the global
  ones and would not turn with it, or a 2D section, whose elements lie in the XY plane.
- An instance without bodies, a zero direction, axis, spacing or angle, more than 4096 bodies in
  the design, and a mesh past the model's node or element limit.

Copies that only partly overlap another body are not refused; look at them
in the viewport.

## Limitations

A pattern cannot be edited or deleted yet, only undone, and its copies cannot be left out one by
one (#1542).

## References

- O. Rodrigues, "Des lois géométriques qui régissent les déplacements d'un système solide dans
  l'espace…", *J. Math. Pures Appl.* 5 (1840) 380–440.
