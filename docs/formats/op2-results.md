# Import nodal displacements from a Nastran OP2 file

**Results → Export → Files → Import VTU ▾ → Import OP2 Displacements** (`results.import.nastran`) shows the displacements of a Nastran run on the mesh that is open. Text decks and [VTU](vtk-results.md) stay the first choice for exchange; this reader is for a run whose only output is the binary OUTPUT2 file. It reads, it never writes.

```json
{"command": "results.import.nastran", "params": {"path": "run.op2", "unit": "mm", "frame": "basic", "subcase": 1}}
```

The import becomes the external result series, as a VTU import does: it replaces the previous one, the model and its own solved steps stay, and saving the project keeps it. The frames hold `displacement` (three components, in the file's unit) and `node_label`.

## What the file does not say

An OP2 file states neither of these, so FieldCraft asks instead of guessing:

- **`unit`**, always: the length unit the run used.
- **`frame`**, the axes the components are along. Nastran writes displacements in each grid point's displacement coordinate system or, when the run asked for it, in the basic system. `"basic"` takes the components as they are. `"axes"` turns them from one rectangular system: `axis` is its first axis, `axis2` a vector in its 1–2 plane, both in basic components. The table `BOUGV1` is basic by definition and needs no `frame`. If the grid points have different output systems, run again with basic output (`PARAM,OUGCORD,BASIC`): the reader takes one system for all points.

`subcase` is asked for when the file has several, and `table` when more than one table holds the subcase.

## Matching the mesh

A displacement belongs to the node whose label is its grid point identifier. The order of the records does not matter. **The file's own mesh is not read**, so the labels are the only link: import onto the mesh the run was made with. An import is refused when a frame leaves a node of the mesh without a displacement or gives one twice. Grid points the mesh has no node for (a coupling's reference point, for example) are left out and listed in the reply under `unmatched_nodes`.

## What is read

| | |
|---|---|
| Tables | `OUGV1`, `BOUGV1`, `OUG1` |
| Values | Real translations, ordered by frame (SORT1) |
| Analyses | Static (one frame at time 0), transient (the frame's time, in seconds), nonlinear static (the load step in place of the time) |
| Words | 32-bit (single precision) and 64-bit (double precision), little or big endian; found from the first block |

Rotations are not kept. The reply names everything else it stepped over: `other_tables` lists the other tables, and `skipped` lists the records of a displacement table that are not read, with subcase, reason and count (eigenvectors, velocities, complex or random results, scalar points, …). Its `source` states the table, subcase, analysis, axes, precision, byte order and unit used.

A file is read in full before anything changes: a truncated file, a block that declares more bytes than the file has, or a value that is not finite is refused, and the results before it stay. Files are limited to 512 MiB, and the frames to the limits of [imported results](vtk-results.md#supported-files).

LS-DYNA d3plot and Abaqus `.fil` are not read.

## How it is checked

The tests write their own small files from the published layout: two frames on nodes 10 and 40 with the records reversed in the second, where (3, 4, 0) at node 10 has the magnitude 5; the same file in both word sizes and byte orders; axes turned by 90° about Z, where it must become (−4, 3, 0); a second subcase with the same labels and times; the same vectors through a VTU file; a missing node, a repeated one, a file cut at every byte and every declared length made excessive. **No file written by Nastran has been read in these tests**: none with clear redistribution rights was at hand.

## References

- Siemens, *NX Nastran DMAP Programmer's Guide*: data block OUG, module OUTPUT2.
- Siemens, *NX Nastran Quick Reference Guide*: parameters POST and OUGCORD.
