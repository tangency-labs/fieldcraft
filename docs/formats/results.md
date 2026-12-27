# Results store

The results store holds the results of a solve as a Zarr v3 hierarchy of groups and arrays: each
array is a named, chunked field (for example the displacement of every node), and each group is a
step or a part of one. It has two containers: the stored entries of the model file (`.fc`) under
`results/`, and a folder beside the model. Both hold the same keys and bytes. The layout, the
commit protocol and the kinds of result are described in later sections.

## Arrays

The layer follows the Zarr storage specification version 3 and the zarr-extensions codec registry.
It reads and writes only the subset below; any other codec, chunk grid, key encoding or data type
is refused with its name.

### Keys and chunk keys

A store key is `/`-joined segments of `a-z 0-9 _ . -`, at most 255 bytes, with no empty segment,
no `.` or `..`, and no segment starting with `.`. An array at key `prefix` has its metadata at
`prefix/zarr.json`. Its chunk at index `[i, j, k]` is at `prefix/c/i/j/k` (the default chunk key
encoding with separator `/`); the key comes from the indices alone, never from file content.

### Metadata

The metadata document is canonical JSON: members in the order below, nested objects with sorted
keys, two-space indent and a final newline. A velocity field of 474 frames on 1,563,264 cells:

```json
{
  "zarr_format": 3,
  "node_type": "array",
  "shape": [474, 1563264, 3],
  "data_type": "float32",
  "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": [1, 262144, 3]}},
  "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}},
  "fill_value": "NaN",
  "codecs": [
    {"configuration": {"endian": "little"}, "name": "bytes"},
    {"configuration": {"elementsize": 4}, "name": "numcodecs.shuffle"},
    {"configuration": {"level": 6}, "name": "gzip"},
    {"name": "crc32c"}
  ],
  "dimension_names": ["frame", "cell", "component"],
  "attributes": {"fieldcraft": {"axis": "time", "on": "cells", "quantity": "velocity", "role": "field"}}
}
```

The reader accepts the zarr-python spelling of the same chain (`storage_transformers: []` and
the members in any order). A group is `{"zarr_format": 3, "node_type": "group", "attributes": {…}}`.

### Data types

`bool`, `uint8`, `uint32`, `uint64`, `int32`, `float32`, `float64` and `complex128` (real and
imaginary `float64` pairs, two values per element). Elements are little-endian. C order: the last
axis is fastest, so a vector field's components are contiguous per entity.

### Codec chain

Each chunk is encoded as `[bitround] → bytes(little) → [numcodecs.shuffle] → [zstd | gzip] → crc32c`.
The `crc32c` codec appends four little-endian bytes of the Castagnoli CRC-32C of the encoded
payload. The shuffle element size is the element size (8 for `complex128`'s parts). FieldCraft writes byte shuffle
and `gzip` level 6 with no header time (lossless); the uncompressed chain is written where asked. `zstd` chunks are
read (at any level, with or without the frame's content checksum) but not written by default.
`bitround` keeps the given number of mantissa bits (lossy, opt-in). The codecs follow the zarr-extensions
registry (`bytes`, `zstd`, `gzip`, `crc32c`, `bitround`) and numcodecs' `numcodecs.shuffle`.

### Fill value and missing chunks

The fill value is `"NaN"` for floats (canonical quiet NaN bit patterns `0x7FC00000` and
`0x7FF8000000000000`), `["NaN", "NaN"]` for `complex128`, `0` for integers and `false` for `bool`.
A chunk key that is absent reads as the fill value. A chunk whose every element equals the fill
value byte for byte is not written; a non-canonical NaN is data and is written.

Edge chunks are stored at the full chunk size, padded with the fill value.

### Limits

| Limit | Value | Refusal |
|---|---|---|
| `zarr.json` size | `MAX_META_BYTES` = 1 MiB | `Limit` |
| dimensions | `MAX_DIMS` = 6 | `Invalid` |
| decoded chunk | `MAX_CHUNK_BYTES` = 64 MiB, checked from `chunk_shape` | `Limit` before any fetch |
| encoded chunk | decoded size + `MAX_ENCODED_SLACK` = 64 KiB | `Limit` |
| shape element count | must fit `u64` | `Invalid` |

A read asks for a region's byte size before fetching anything; a region over the caller's
`max_bytes` is refused.

### Reading a store from Python

```python
import zarr
root = zarr.open_group("bracket.results", mode="r")
```

zarr-python 3 opens a folder store and reads the arrays by name. The stores in
`crates/io/tests/zarr/py` were written by zarr-python; `crates/io/tests/zarr_array.rs` reads them and
checks the values.

## Layout

A results store holds one Zarr v3 group per step, under a root index. Every group carries a `zarr.json`
(Zarr v3 has no implicit groups); an array carries its metadata in its own `zarr.json`.

### The tree

```
zarr.json                       root index: attributes.fieldcraft (see below)
s-<id>/zarr.json                step group: attributes.fieldcraft = {"head": {…}, "frames": {set: count}}
s-<id>/nodes                    labels: entity list (uint32, ascending)
s-<id>/elements                 labels
s-<id>/supports/<name>          support: row indices into an entity list (uint32, ascending)
s-<id>/<field>                  field: [entity] or [entity, component]
s-<id>/tables/<table>/<column>  table column: one row per record, [rows] or [rows, component]
s-<id>/<name>_offsets           ragged pair: uint64 offsets, in items; starts at 0, ends at the item count
s-<id>/<name>_values            ragged pair: the items' values, [items] or [items, component]
s-<id>/state/…                  restart state (lossless)
s-<id>/<set>/<axis>             frame set axis: float64, one value per frame
s-<id>/<set>/<field>            framed field: [frame, rows(on), comps…] or [frame, nz, ny, nx(, comps)]
```

### Root index

The root `zarr.json` holds the store version, the generator and the steps:

```json
{"attributes": {"fieldcraft": {"generator": "FieldCraft 0.10.0", "results": 1,
  "running": {},
  "steps": {"Flow": {"definition": "<64 hex digits>", "id": "s-3fa1c09b7d2e4a10",
                     "kind": "fluid.fv", "schema": 1, "state": "complete"}}}},
 "node_type": "group", "zarr_format": 3}
```

A reader refuses a `results` version above its own with a message naming the generator. A step name is a
valid step name; its `id` is `"s-"` followed by the first 16 hex digits of the SHA-256 of the name, so two
names differ in folder name on every platform. `state` is `complete`, `partial` or `running`. A step being
written is under `s-<id>.run/` and listed under `running` until it commits.

### Roles

Each array's `attributes.fieldcraft.role` says what it is:

| Role | Holds | Other attributes |
|---|---|---|
| `labels` | an entity list, strictly ascending | |
| `support` | rows of an entity list, strictly ascending | `on`: the entity list |
| `field` | values over an entity list or support | `on`, `components`, `quantity` (optional), `solved` (`"float64"` when stored single) |
| `column` | one table column | |
| `ragged` | items of a ragged pair | |
| `text` | UTF-8 strings: offsets in bytes and the bytes | |
| `axis` | a frame set's axis, one float64 per frame | `set` |

Field dimension names are `[on]` or `[on, "component"]`, with `/` in `on` written as `.`.
A `single` field stores float32; a lossy field under `state/` or `checkpoints/` is refused.

### Frame sets

A frame set (`frames`, `frames_wall`, …) is a group under the step with an axis array and framed fields.
Each framed field has `[frame, rows(on), comps…]` (over an entity list or support, `on`) or
`[frame, nz, ny, nx(, comps)]` (a lattice, `grid` = `[nz, ny, nx]`, one frame per chunk). Its attributes carry
`on` or `grid`, `components`, `axis` (the axis name), `index` (its position among the set's fields, the order a push
takes them) and `solved` when stored single.

Frames per chunk are `max(1, 2^22 / chunk bytes of one frame)`, capped at the planned frame count; a lattice
chunk holds one frame and at most 64 cells per axis. The planned count is set at creation (at most 1,000,000)
and each array is trimmed to its durable frames on finish, so a third-party reader sees fill values for
frames not yet written.

Commit rule: a push writes the frame's chunks and the axis value; `flush` makes them durable and returns the
count; `StepWriter::commit` writes that count in the step group's `frames` in one atomic `set`. A frame is
read only below the committed count: a reader past it gets `Invalid` ("frame k of n committed"), and a
fresh reader after a crash, a cancelled run or a refused push sees the last commit. `reopen` at the committed
count cuts the arrays back to it and resumes. The head is committed with the counts, in the same write.

### Heads

The head holds the step's names, counts and flags: statistics' counts, the stop reason, which optional
members are present. It lives in the step group's `zarr.json`, which is capped at 1 MiB. JSON holds no NaN
or infinity, so a float is a head member only when its kind's check holds it finite (a lattice's grid and
port properties). Every other scalar float (totals, statistics, references, factors) is a column of the
one-row table `summary`, kept bit for bit, NaN payloads and infinities included; an optional one has the
flag column `<name>_present`. Anything that grows with the model (per-element lists, warnings, histories,
loads, bodies) is an array, never a head member. A commit that would exceed the cap is refused and the
previous commit still reads.

### Tables, text and supports

A table's columns share one row count; a text column is a table member too, its rows counted from its
offsets. A record member of several values (`[f64; 6]`) is one column with six components. A support
names the entity list it indexes in `on`.

### Reading

`StepReader::open(store, prefix, max_bytes)` reads the head and frame counts and lists the arrays. Each
read refuses a whole-array load over `max_bytes`. An absent array reads as empty. `unread()` names the
arrays no read has asked for, so a caller can report what it did not use.

### Versions

The store version is `results: 1`. A layout change a reader cannot ignore raises it; an added array or
head member does not. A step's `schema` versions its kind's meaning. A kind that gains an optional
array writes it only when the result has it and reads its absence as empty, so results stored before
it open unchanged and keep their schema (the `explicit` kind's rotations, angular velocities, beam
section forces and constraint moments); a change that older readers would misread raises the schema.

### Kinds

| Kind | Schema | Written by |
|---|---|---|
| `static` | 1 | the linear static solve: `nodes`, `displacement`, `rotation`, `reaction` and `reaction_moment` (supports `reacted_force`, `reacted_moment`), `stress`, `von_mises`, `temperature`, tables `elements`, `shells`, `beams` (each end's axes as `first_axes`, `second_axes`: 9 components, row by row), `reference_points`, `warnings`; `summary` (`applied_total`, `reaction_total`); stats and whether `reaction`, `reaction_moment` and `temperature` were solved in the head |
| `static` (nonlinear) | 1 | a nonlinear static step adds: frame set `frames` (axis `load_factor`) with `displacement` and `stress` (NaN rows for a frame without stress); table `frames` (`stress_present`, ragged `reaction_rows`, `reaction`, `reference_points`); table `increments` (number, load factor, size, converged, cutback, pivots, augmentations; ragged per-iteration norms); table `critical_points`; tables `end_state` (u, external, dead external, internal over the dofs), `end_state_elements` (ragged committed state), `end_state_contacts`; temperature weights and offsets on the nodes; tables `contacts` and `frame_contacts` (per-node data as ragged members, status as an index into the head's `contact_status_names`); table `follower_loads` (name, magnitude); iterations in the head |
| `frequency` | 1 | a natural frequency solve: `nodes`; frame set `modes` (axis `mode`: 0, 1, …) with `shape` and `rotation` (NaN rows for a mode without one); table `modes` (eigenvalue, frequency, participation, effective mass, rotation participation and effective mass, `rotation_present`, ragged `point_shape`); table `reference_points` (name, label); `warnings`; `summary` (`total_mass`, `total_mass_axis`, `center_of_mass`, `total_inertia`); stats in the head |
| `buckling` | 1 | a buckling solve: as `frequency`, without the totals; table `negative_factors` (factor); `summary` (`shift`, optional); the count below the shift in the head |
| `cavity` | 1 | an electromagnetic cavity solve: `nodes`; frame set `modes` (axis `mode`) with `field`; table `modes` (frequency, quality with `quality_present`); order, null space and stats in the head |
| `harmonic` | 1 | a steady-state harmonic solve: `nodes`; frame set `frames` (axis `frequency`, each positive) with complex `displacement` and `rotation` (NaN rows for a frame without rotation); table `frames` (`rotation_present`, ragged `point_motion`: real then imaginary parts); table `reference_points`; `warnings`; stats in the head |
| `heat` | 1 | a heat transfer solve: `nodes`; frame set `frames` (axis `time`) with `temperature`; `flux` and `reaction` on the nodes when solved; table `elements` (label, kind, ragged flux points); `warnings`; table `loads` (name, kind, heat); `summary` (`applied_total`, `reaction_total`); stats in the head |
| `magnetostatic` | 1, 2 | Both schemas store `nodes`, nodal `potential` and `b`, `elements` with ragged field points, `warnings`, and `bodies` by name. Planar steps use schema 1 with only `step` and `stats` in the head and body columns `force` in N/m and `torque` in N. Axisymmetric steps use schema 2 with `formulation` set to `axisymmetric` in the head, Aφ in `potential`, [Br, Bz, 0] in `b` and total `axial_force` in N. |
| `driven` | 1, 2 | a driven electromagnetic sweep (no nodal field): table `ports` (port, mode, `sides`: broad and narrow, or a lumped port's width across the gap and then the gap's length, whichever is longer, `cutoffs`: its own and the next mode's; schema 2 adds `resistance`: a lumped port's reference resistance in ohms); table `points` (frequency; ragged `s`: the S-matrix's (re, im) entries row by row, `beta` (re, im) and `absorbed` per port; `far_field_present`, `far_field_power`; ragged `pattern`: θ, φ, E_θ and E_φ (re, im), directivity, cross-section); `warnings`; order and stats in the head. A result with a lumped port (mode `lumped`) is schema 2, any other schema 1. An absent absorbed share, power, directivity or cross-section is NaN, as are a lumped port's cutoffs and `beta` (it has none) and the `resistance` of a port of another mode: every present one is finite |
| `explicit`, `implicit_dynamic` | 1 | an explicit or implicit dynamic run (one mapping): `nodes`, `elements`; frame set `frames` (axis `time`) with `displacement`, `velocity`, `rotation` and `angular_velocity` on the nodes and `stress`, `strain`, `plastic_strain`, `damage`, `temperature`, `failed` on the elements, each declared when a frame has it (table `frames` holds `<field>_present`, optional ragged `beam_label`, `beam_first_axes`, `beam_second_axes`, `beam_ends` for beam section end forces, and optional ragged `shell_label`, `shell_axes` with table `frame_shells` (`forces`, `bottom`, `middle`, `top`) for shell section forces and surface stresses; a frame without a declared field stores NaN or false); table `history` (time, increment, 12 energies, momentum, constraint force, optional constraint moment; ragged contact forces and history-node displacement, velocity, optional rotation and angular velocity) and `history_nodes`; tables `controlling`, `eroded`, `contacts` (ragged adjusted node, element, face and depth); `summary` (energies, initial kinetic energy, time, total mass, initial increment, and with mass scaling its target increment, added mass and fraction: they may be NaN after an unstable run); table `mass_scaling_sections` (name, added mass); increments, completion and the mass-scaled element count in the head |
| `fluid.lattice` | 1 | a lattice Boltzmann flow solve: the grid (origin, spacing, cells), open faces, port properties, the stats' counts and backend, and the steady report's reason, quantities and message in the head; `summary` (`temperature_reference`, `stats`: time step, end time, τ⁺, τ⁻, magic, velocity, lattice velocity, Mach; optional `tau_thermal`, `eddy_viscosity_ratio`; `steady`: tolerance, window); table `solid` (indices of the solid cells); frame set `frames` (axis `time`) with lattice fields `velocity` and `pressure` and, when the run has them, `temperature`, `fill` and `density` (float32, `[frame, nz, ny, nx(, 3)]`, x fastest as the solver's cell index; NaN for a frame without a declared field); table `frames` (step, mass, presence flags); tables `history` (sample times), `forces`, `heat`, `zones` (ragged series per monitor), `surface`, `solids`, `baffles` (name, area, each side's temperature and heat flux with presence flags); tables `steady_samples` (step, time; ragged values with a count per quantity, changes with presence flags) and `steady_averages` (from, samples; ragged mean, rms, min, max); `warnings` |
| `fluid.fv` | 1 | a finite-volume flow solve: `cells` and `nodes`; frame set `frames` (axis `time`) with float32 `velocity`, `pressure` (gauge pressure in Pa) and `vorticity` on the cells (quantity `angular_velocity`, in 1/s; stored, as the io layer has no mesh geometry to derive it); table `history` (time); tables `force_groups` (name, moment point; ragged forces and moments per time), `probes` (point, cell; ragged velocity and pressure) and `monitors` (id; ragged times and values); support `wall` of the cells next to a wall; `summary` (`stats`: dt, sound speed, Mach, line bound; optional `reference` and `normal`); the statistics' counts and backend and the stop reason in the head; `warnings` |

### Magnetic energy

Both magnetic schemas support an optional `energy` table. Its `label` column follows
the solved elements in strictly increasing order. Each row stores `value` (J/m for
planar steps or J for a full revolution) and mean `density` (J/m³) as finite,
nonnegative float64 values. The step total and named-set sums are computed in label
order on demand. The field-point records are unchanged.

Readers that predate the table can ignore it. When the table is absent, probes omit
energy and density. An explicit `energy_sets` request requires a new solve.

### Opening magnetic results in older versions

The project stays at format 7. A reader that supports only magnetostatic schema 1
can still display newly saved planar results. It skips schema 2 steps with a warning.
**Saving over the project in that older version can discard the skipped results.**
Use a separate copy when editing in an older version.
