# Zarr v3 conformance fixtures

`py/` holds four small Zarr v3 folder stores written by zarr-python 3.4.2 (numcodecs 0.17.1) with the script
below (`python -I make.py crates/io/tests/zarr/py`). The values are our own. `crates/io/tests/zarr_array.rs` reads them
and compares with the values the script wrote.

```python
# Writes the zarr-python conformance fixtures of crates/io/tests/zarr/py (zarr-python 3, numcodecs).
import sys, numpy as np, zarr
from zarr.codecs import BytesCodec, GzipCodec, ZstdCodec, Crc32cCodec
from zarr.codecs.numcodecs import Shuffle

out = sys.argv[1]

def make(name, data, chunks, compressors, fill):
    zarr.create_array(store=f"{out}/{name}", data=data, chunks=chunks, filters=None,
                      serializer=BytesCodec(endian="little"), compressors=compressors,
                      fill_value=fill, zarr_format=3, overwrite=True)

make("f32_gzip", (np.arange(21, dtype=np.float32).reshape(7, 3) * 0.5 - 3.0), (4, 3),
     [GzipCodec(level=5), Crc32cCodec()], float("nan"))
make("f64_zstd", np.array([1.0, -2.5, 1e-300, 6.02214076e23, np.pi]), (2,),
     [ZstdCodec(level=0, checksum=False), Crc32cCodec()], float("nan"))
make("u32_raw", np.arange(10, dtype=np.uint32) * 7 + 1, (4,), [Crc32cCodec()], 0)
make("f32_shuffle_zstd", np.linspace(-1.0, 1.0, 6, dtype=np.float32), (6,),
     [Shuffle(elementsize=4), ZstdCodec(level=3, checksum=False), Crc32cCodec()], float("nan"))
print(zarr.__version__)
```
