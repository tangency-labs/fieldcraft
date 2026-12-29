# Gmsh MSH meshes

FieldCraft reads (`mesh.import.orphan`) and writes (`mesh.export.msh`) version 4.1 of the MSH
format, as the [Gmsh reference manual](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format)
describes it. It reads ASCII and binary files and writes ASCII. No Gmsh code is used.

## What is written

The export takes a mesh of tet4, wedge6 and hex8 elements. It refuses shells, members, pyramids,
quadratic elements and mesh ties, and names the first element it cannot write. Every check runs
before the target file is opened, so a refusal leaves an existing file as it was.

| Model | File |
|---|---|
| Node and element labels | Node and element tags, gaps included |
| An element set in `volumes` | A physical volume (dimension 3) |
| A face set in `surfaces` | A physical surface (dimension 2) |

Physical tags count from 1 in the order the sets are given, separately in each dimension: tag 1
of dimension 2 and tag 1 of dimension 3 are different groups. Read a group by both numbers. A set
that has elements and faces may be given in both lists, which makes two groups of the same name.
Sets that were not given are not in the file; the reply lists them as `sets_not_written`.

An MSH element belongs to one entity, and an entity to any number of physical groups. The export
makes one entity for each combination of sets that occurs, so overlapping sets keep all their
members. Entity numbers carry no other meaning, and the entities do not say what bounds them.

## Boundary elements

MSH describes a boundary by surface elements, which need tags of their own. The export numbers
them after the largest element tag, ordered by the element face they lie on. They are a selection
of faces and add no stiffness: a reader that wants only the solid should leave dimension 2 out.

An interior face gets one surface element that stands for the faces of both elements beside it.
Its nodes run as the face of the lower-numbered element does. A set holding only one side of an
interior face is refused, because a surface element cannot say which side is meant.

The reply gives the first 100 in `boundary`. A `$Comments` section at the end of the file lists
all of them, one per line: the surface element tag, then an element and its FieldCraft face
number for each side. Readers of the format skip that section.

## Length unit

The format has no length unit. The export writes in `unit`, or in the model's current length unit
without it, and states it in the reply (`coordinate_unit`) and in a `$Comments` section. Tell the
reader which it is. The import takes the coordinates to be in the current length unit.

Numbers are written with as many digits as it takes to read the same value back. Converting to
another unit and back can change the last digit; `"unit": "m"`, the unit the model is stored in,
changes nothing.

## Groups of the same name

The set names of a model are unique, whatever they hold. A file may still use one name for a
surface and a volume group. The import then refuses, naming both groups, until one has an alias:

```json
{"command": "mesh.import.orphan", "params": {
  "path": "part.msh",
  "aliases": [{"dimension": 2, "tag": 2, "name": "PairFace"}]
}}
```

Each set in the reply gives the `dimension`, `tag` and `file_name` of the group it came from, so
results can be returned under the file's own numbers.
