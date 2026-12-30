# Section cuts

**Results > Cut** (`results.cut`) measures a nodal field on a plane through the solid elements: how
much material the plane crosses, the field's mean over it, and its smallest and largest values with
where they are. The view is cut on the same plane, as a [section view](mcp.md) (`view.section`)
does it.

```json
{"command": "results.cut", "params": {"step": "Load", "field": "von_mises", "plane": "x", "at": "40 mm"}}
```

## The plane

`plane` (`x`, `y` or `z`) with `at`, the coordinate along that axis (the middle of the mesh when
left out), or `origin` and `normal` for any direction. Coordinates are those of the undeformed
model, also when the view shows the deformed shape. `flip` changes which side the view takes away,
not the numbers.

`set` cuts one set's elements only: a single part of an assembly, say.

## The reply

| Key | Meaning |
|---|---|
| `area`, `centroid` | The area of material cut, and its centre |
| `mean` | The field's mean over the valued area. Mean × (area − `area_without_value`) is its integral. For a heat flux that integrates the flux magnitude, which is heat through the cut only when the flux is normal to the plane and has one direction |
| `min`, `max` | `value`, `at` (where) and `element` |
| `elements` | How many elements are cut |
| `area_without_value` | Only when the field has no value on part of the cut; the mean leaves that part out |
| `units`, `field_title` | The units of the numbers |

`path` writes a CSV with a row per triangle of the cut: `x,y,z,value,area,element`, its middle, the
field's mean on it, its area and its element.

## Method

Each solid element is split into linear tetrahedra, and the plane cuts each in a triangle or a
quadrilateral. On every triangle the field is taken at the corners, for the extremes, and at the
middles of the edges, a third of the area each, for the mean: a rule exact for quadratic fields
(G. Strang, G. J. Fix, *An Analysis of the Finite Element Method*, 1973). The value at a point is
the element's own, by its shape functions, as in a [path plot](path-plots.md).

A plane along element faces measures them, from whichever side their elements are on. A face that two
elements share, or two parts with matching nodes, counts once.

## Limitations

- Where two parts with different meshes touch on the plane itself, each part's faces are measured, so the
  contact area counts twice: cut one part's `set`, or move the plane off the interface.
- Solid elements only: shells, beams and 2D elements are not cut.
- The curved edges of quadratic elements are cut as chords, so the area of a curved section is that
  of the polygon through the element's corners (and mid-side nodes for tet10). The extremes are the
  largest and smallest sampled values, at the corners and edge midpoints of each triangle. A peak
  inside a triangle can be missed by any amount, so the extremes may not be the field's true extremes.
- The von Mises and other derived stresses are interpolated from their values at the nodes.
- Factors of safety and fatigue fields are refused: they are infinite where nothing is stressed.
- A mean stress × area is not a section force of a shell or beam model, and the nodal stresses it
  integrates are averaged between elements: on a coarse mesh it differs from the applied load.
- Results solved on a grid (`solve.static.grid`) or in a fluid are not cut; `results.slice` shows a
  fluid's fields on a plane.
