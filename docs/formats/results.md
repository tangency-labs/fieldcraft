# Results store

The results store holds the results of a solve as a Zarr v3 hierarchy of groups and arrays: each
array is a named, chunked field (for example the displacement of every node), and each group is a
step or a part of one. It has two containers: the stored entries of the `.fieldcraft` file under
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
    {"configuration": {"checksum": true, "level": 1}, "name": "zstd"},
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
payload. The shuffle element size is the element size (8 for `complex128`'s parts). `zstd` is
written at level 1 with each frame's content checksum (either is read); `gzip` is written at a level from 0 to 9 with no header time.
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
