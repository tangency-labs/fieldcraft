//! The Zarr v3 array layer of the results store: metadata, whole, chunk, row and region reads,
//! fill-value sparsity, limits, and the zarr-python fixtures.

use std::cell::Cell;
use std::fs;
use std::ops::Range;
use std::path::Path;

use fieldcraft_io::Error;
use fieldcraft_io::store::{DirStore, Key, MemoryStore, ReadStore, WriteStore};
use fieldcraft_io::zarr::array::{Array, from_f32, from_f64, to_f32, to_f64, to_u32, write_array};
use fieldcraft_io::zarr::codec::{Compressor, DataType, Pipeline};
use fieldcraft_io::zarr::meta::{ArrayMeta, MAX_META_BYTES, group_attributes, group_bytes};
use serde_json::{Value, json};

/// A store budget no test reaches.
const BUDGET: u64 = 1 << 30;
/// The canonical quiet NaNs the fill value is written as, given explicitly so the sign bit is fixed.
const NAN32: f32 = f32::from_bits(0x7FC0_0000);
const NAN64: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// A fixed pseudo-random sequence: no `rand` dependency, the same values on every platform.
struct Lcg(u64);

impl Lcg {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 33
    }
}

/// A store that counts the `get` calls it serves.
struct Counting<'a> {
    inner: &'a MemoryStore,
    gets: Cell<usize>,
}

impl ReadStore for Counting<'_> {
    fn get(&self, key: &Key, max: u64) -> fieldcraft_io::Result<Option<Vec<u8>>> {
        self.gets.set(self.gets.get() + 1);
        self.inner.get(key, max)
    }

    fn get_range(&self, key: &Key, offset: u64, len: u64) -> fieldcraft_io::Result<Option<Vec<u8>>> {
        self.inner.get_range(key, offset, len)
    }

    fn len(&self, key: &Key) -> fieldcraft_io::Result<Option<u64>> {
        self.inner.len(key)
    }

    fn list_dir(&self, prefix: Option<&Key>) -> fieldcraft_io::Result<Vec<String>> {
        self.inner.list_dir(prefix)
    }
}

fn zstd_pipeline() -> Pipeline {
    Pipeline { keepbits: None, shuffle: true, compressor: Compressor::Zstd { level: 1 } }
}

fn meta(shape: &[u64], chunk_shape: &[u64], data_type: DataType) -> ArrayMeta {
    ArrayMeta {
        shape: shape.to_vec(),
        chunk_shape: chunk_shape.to_vec(),
        data_type,
        pipeline: zstd_pipeline(),
        dimension_names: Vec::new(),
        attributes: Value::Null,
    }
}

/// The values of an array of `shape`: element `i` (C order) is `i * 0.25 - 3`.
fn source(shape: &[u64]) -> Vec<f64> {
    let n: u64 = shape.iter().product();
    (0..n).map(|i| i as f64 * 0.25 - 3.0).collect()
}

/// Every index of the box of `extent` (`0..extent[i]` per axis), in C order: last axis fastest.
fn indices(extent: &[u64]) -> Vec<Vec<u64>> {
    let mut out = vec![Vec::new()];
    for &n in extent {
        out = out
            .iter()
            .flat_map(|prefix| {
                (0..n).map(move |i| {
                    let mut index = prefix.clone();
                    index.push(i);
                    index
                })
            })
            .collect();
    }
    out
}

/// The C-order position of `index` in an array of `shape`.
fn flat(index: &[u64], shape: &[u64]) -> usize {
    index.iter().zip(shape).fold(0, |acc, (&i, &n)| acc * n as usize + i as usize)
}

/// The values of `ranges` of an array of `shape` holding `values`, in C order.
fn expected_region(values: &[f64], shape: &[u64], ranges: &[Range<u64>]) -> Vec<f64> {
    let extent: Vec<u64> = ranges.iter().map(|r| r.end - r.start).collect();
    indices(&extent)
        .iter()
        .map(|local| {
            let global: Vec<u64> = local.iter().zip(ranges).map(|(&i, r)| r.start + i).collect();
            values[flat(&global, shape)]
        })
        .collect()
}

/// One chunk as it is decoded: its elements in C order, the padding past the array's edge NaN.
fn expected_chunk(values: &[f64], shape: &[u64], chunk: &[u64], index: &[u64]) -> Vec<f64> {
    let origin: Vec<u64> = index.iter().zip(chunk).map(|(&i, &c)| i * c).collect();
    indices(chunk)
        .iter()
        .map(|local| {
            let global: Vec<u64> = local.iter().zip(&origin).map(|(&l, &o)| o + l).collect();
            if global.iter().zip(shape).all(|(&g, &n)| g < n) { values[flat(&global, shape)] } else { NAN64 }
        })
        .collect()
}

fn bits64(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn bits32(values: &[f32]) -> Vec<u32> {
    values.iter().map(|v| v.to_bits()).collect()
}

/// The valid document of a 2 × 3 float32 array, as JSON, for the refusal cases to change.
fn valid_doc() -> Result<Value, Error> {
    let bytes = meta(&[4, 3], &[2, 3], DataType::F32).to_bytes()?;
    serde_json::from_slice(&bytes).map_err(|e| Error::Invalid(e.to_string()))
}

/// The error `from_bytes` gives the valid document after `mutate` changed it, or `None` when it accepts.
fn refusal(mutate: impl FnOnce(&mut Value)) -> Result<Option<Error>, Error> {
    let mut doc = valid_doc()?;
    mutate(&mut doc);
    let bytes = serde_json::to_vec(&doc).map_err(|e| Error::Invalid(e.to_string()))?;
    Ok(ArrayMeta::from_bytes(&bytes).err())
}

#[test]
fn meta_round_trip() -> Result<(), Error> {
    let types = [DataType::Bool, DataType::U8, DataType::U32, DataType::U64, DataType::I32, DataType::F32, DataType::F64, DataType::C128];
    let pipelines = [zstd_pipeline(), Pipeline { keepbits: None, shuffle: false, compressor: Compressor::Gzip { level: 6 } }];
    for data_type in types {
        for pipeline in &pipelines {
            for dims in [1usize, 6] {
                let shape = vec![3u64; dims];
                let chunk_shape = vec![2u64; dims];
                let m = ArrayMeta {
                    shape,
                    chunk_shape,
                    data_type,
                    pipeline: pipeline.clone(),
                    dimension_names: (0..dims).map(|i| format!("d{i}")).collect(),
                    attributes: json!({"fieldcraft": {"role": "field"}}),
                };
                assert_eq!(ArrayMeta::from_bytes(&m.to_bytes()?)?, m, "{data_type:?}, {dims} dimensions");
            }
        }
    }
    Ok(())
}

#[test]
fn meta_example_bytes() -> Result<(), Error> {
    let m = ArrayMeta {
        shape: vec![474, 1_563_264, 3],
        chunk_shape: vec![1, 262_144, 3],
        data_type: DataType::F32,
        pipeline: zstd_pipeline(),
        dimension_names: ["frame", "cell", "component"].map(String::from).to_vec(),
        attributes: json!({"fieldcraft": {"role": "field", "on": "cells", "axis": "time", "quantity": "velocity"}}),
    };
    assert_eq!(m.to_bytes()?, include_bytes!("zarr/example.json").as_slice());
    Ok(())
}

#[test]
fn meta_refusals() -> Result<(), Error> {
    assert!(refusal(|_| {})?.is_none(), "the valid document reads");
    let refused = [
        refusal(|d| d["zarr_format"] = json!(2))?,
        refusal(|d| d["node_type"] = json!("group"))?,
        refusal(|d| d["chunk_grid"]["name"] = json!("rectangular"))?,
        refusal(|d| d["chunk_key_encoding"]["configuration"]["separator"] = json!("."))?,
        refusal(|d| d["storage_transformers"] = json!([{"name": "x"}]))?,
        refusal(|d| {
            d["shape"] = json!([]);
            d["chunk_grid"]["configuration"]["chunk_shape"] = json!([]);
        })?,
        refusal(|d| {
            d["shape"] = json!([1, 1, 1, 1, 1, 1, 1]);
            d["chunk_grid"]["configuration"]["chunk_shape"] = json!([1, 1, 1, 1, 1, 1, 1]);
        })?,
        refusal(|d| d["shape"] = json!([4]))?,
        refusal(|d| d["chunk_grid"]["configuration"]["chunk_shape"] = json!([0, 3]))?,
        refusal(|d| d["data_type"] = json!("float16"))?,
        refusal(|d| d["foo"] = json!(1))?,
        refusal(|d| d["fill_value"] = json!(0))?,
        refusal(|d| d["dimension_names"] = json!(["a"]))?,
    ];
    for (case, error) in refused.iter().enumerate() {
        assert!(matches!(error, Some(Error::Invalid(_))), "refusal {case} gives {error:?}");
    }
    let oversized = vec![b' '; MAX_META_BYTES as usize + 1];
    assert!(matches!(ArrayMeta::from_bytes(&oversized), Err(Error::Limit(_))));
    Ok(())
}

#[test]
fn arrays() -> Result<(), Error> {
    let cases: [(&[u64], &[u64]); 8] = [
        (&[5], &[5]),
        (&[5], &[2]),
        (&[7, 3], &[7, 3]),
        (&[7, 3], &[4, 2]),
        (&[4, 10, 3], &[2, 5, 3]),
        (&[4, 10, 3], &[3, 4, 2]),
        (&[2, 5, 5, 5], &[1, 5, 5, 1]),
        (&[2, 5, 5, 5], &[2, 2, 3, 4]),
    ];
    for (shape, chunk) in cases {
        let mut store = MemoryStore::new(BUDGET);
        let prefix = Key::new("a")?;
        let m = meta(shape, chunk, DataType::F64);
        let values = source(shape);
        write_array(&mut store, &prefix, &m, &from_f64(&values))?;
        let array = Array::open(&store, &prefix)?;
        for index in indices(&m.grid()) {
            let got = to_f64(&array.read_chunk(&index)?)?;
            assert_eq!(bits64(&got), bits64(&expected_chunk(&values, shape, chunk, &index)), "chunk {index:?} of {shape:?}/{chunk:?}");
        }
        for len in 1..=2u64 {
            for start in 0..(shape[0] + 1 - len) {
                let mut ranges: Vec<Range<u64>> = shape.iter().map(|&n| 0..n).collect();
                ranges[0] = start..start + len;
                let got = to_f64(&array.read_rows(start..start + len, u64::MAX)?)?;
                assert_eq!(bits64(&got), bits64(&expected_region(&values, shape, &ranges)), "rows {start}+{len} of {shape:?}");
            }
        }
        let mut lcg = Lcg(0x9E37_79B9_7F4A_7C15 ^ shape.len() as u64);
        for _ in 0..50 {
            let ranges: Vec<Range<u64>> = shape
                .iter()
                .map(|&n| {
                    let start = lcg.next_u64() % n;
                    let len = 1 + lcg.next_u64() % (n - start);
                    start..start + len
                })
                .collect();
            let got = to_f64(&array.read_region(&ranges, u64::MAX)?)?;
            assert_eq!(bits64(&got), bits64(&expected_region(&values, shape, &ranges)), "region {ranges:?} of {shape:?}");
        }
    }
    Ok(())
}

#[test]
fn sparsity() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let m = meta(&[8], &[2], DataType::F32);
    let prefix = Key::new("s")?;
    write_array(&mut store, &prefix, &m, &from_f32(&[NAN32; 8]))?;
    assert_eq!(store.list_dir(Some(&prefix))?, vec!["zarr.json"]);

    let mut finite = [NAN32; 8];
    finite[5] = 1.5;
    write_array(&mut store, &prefix, &m, &from_f32(&finite))?;
    assert_eq!(store.list_dir(Some(&Key::new("s/c")?))?, vec!["2"]);
    let array = Array::open(&store, &prefix)?;
    assert_eq!(bits32(&to_f32(&array.read_rows(0..8, u64::MAX)?)?), bits32(&finite));

    write_array(&mut store, &prefix, &m, &from_f32(&[NAN32; 8]))?;
    assert!(store.list_dir(Some(&Key::new("s/c")?))?.is_empty(), "the chunk that held data is erased");

    let odd = f32::from_bits(0x7FC0_0001);
    let mut data = [NAN32; 8];
    data[0] = odd;
    let nonc = Key::new("n")?;
    write_array(&mut store, &nonc, &m, &from_f32(&data))?;
    assert_eq!(store.list_dir(Some(&Key::new("n/c")?))?, vec!["0"], "a non-canonical NaN is data");
    let array = Array::open(&store, &nonc)?;
    assert_eq!(bits32(&to_f32(&array.read_rows(0..8, u64::MAX)?)?), bits32(&data));

    // Rewriting a prefix with a smaller grid leaves none of the old chunks behind.
    let shrink = Key::new("g")?;
    write_array(&mut store, &shrink, &m, &from_f32(&[1.0; 8]))?;
    let small = ArrayMeta { shape: vec![4], ..m.clone() };
    write_array(&mut store, &shrink, &small, &from_f32(&[2.0; 4]))?;
    assert_eq!(store.list_dir(Some(&Key::new("g/c")?))?, vec!["0", "1"]);
    Ok(())
}

#[test]
fn limits() -> Result<(), Error> {
    let big = meta(&[1 << 20, 1 << 20], &[1 << 20, 1 << 20], DataType::F64);
    assert!(matches!(big.chunk_bytes(), Err(Error::Limit(_))));
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("big")?;
    store.set(&Key::new("big/zarr.json")?, &big.to_bytes()?)?;
    let counting = Counting { inner: &store, gets: Cell::new(0) };
    let array = Array::open(&counting, &prefix)?;
    counting.gets.set(0);
    assert!(matches!(array.read_chunk(&[0, 0]), Err(Error::Limit(_))));
    assert_eq!(counting.gets.get(), 0, "no chunk is fetched for a chunk over the cap");

    let small = meta(&[4, 3], &[2, 3], DataType::F64);
    let rows = Key::new("r")?;
    write_array(&mut store, &rows, &small, &from_f64(&source(&[4, 3])))?;
    let array = Array::open(&store, &rows)?;
    assert!(matches!(array.read_rows(0..4, 4 * 3 * 8 - 1), Err(Error::Limit(_))));
    assert_eq!(array.read_rows(0..4, 4 * 3 * 8)?.len(), 96);

    let overflow = refusal(|d| {
        d["shape"] = json!([1u64 << 40, 1u64 << 40]);
        d["chunk_grid"]["configuration"]["chunk_shape"] = json!([1, 1]);
    })?;
    assert!(matches!(overflow, Some(Error::Invalid(_))));
    Ok(())
}

#[test]
fn zarr_python_fixtures() -> Result<(), Error> {
    let store = DirStore::open(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/zarr/py")))?;
    let whole = |name: &str| -> Result<(Vec<u64>, Vec<u8>), Error> {
        let array = Array::open(&store, &Key::new(name)?)?;
        let shape = array.meta().shape.clone();
        let ranges: Vec<Range<u64>> = shape.iter().map(|&n| 0..n).collect();
        Ok((shape, array.read_region(&ranges, u64::MAX)?))
    };

    let (shape, bytes) = whole("f32_gzip")?;
    assert_eq!(shape, vec![7, 3]);
    let expected: Vec<f32> = (0..21).map(|i| i as f32 * 0.5 - 3.0).collect();
    assert_eq!(bits32(&to_f32(&bytes)?), bits32(&expected));

    let (_, bytes) = whole("f64_zstd")?;
    let expected = [1.0, -2.5, 1e-300, 6.02214076e23, std::f64::consts::PI];
    assert_eq!(bits64(&to_f64(&bytes)?), bits64(&expected));

    let (_, bytes) = whole("u32_raw")?;
    let expected: Vec<u32> = (0..10).map(|i| i * 7 + 1).collect();
    assert_eq!(to_u32(&bytes)?, expected);

    let (_, bytes) = whole("f32_shuffle_zstd")?;
    let expected = [0xbf80_0000u32, 0xbf19_999a, 0xbe4c_cccd, 0x3e4c_cccd, 0x3f19_999a, 0x3f80_0000];
    assert_eq!(bits32(&to_f32(&bytes)?), expected.to_vec());
    Ok(())
}

#[test]
fn dir_round_trip() -> Result<(), Error> {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join("zarr-array-dir");
    fs::create_dir_all(&root).map_err(|e| Error::Io(e.to_string()))?;
    let mut store = DirStore::open(&root)?;
    let prefix = Key::new("d")?;
    let shape = [7u64, 3];
    let m = meta(&shape, &[4, 2], DataType::F64);
    let values = source(&shape);
    write_array(&mut store, &prefix, &m, &from_f64(&values))?;
    let array = Array::open(&store, &prefix)?;
    let got = to_f64(&array.read_region(&[0..7, 0..3], u64::MAX)?)?;
    assert_eq!(bits64(&got), bits64(&values));
    Ok(())
}

#[test]
fn attributes_sorted() -> Result<(), Error> {
    let m = ArrayMeta { attributes: json!({"b": 1, "a": 2}), ..meta(&[2], &[2], DataType::U8) };
    let text = String::from_utf8(m.to_bytes()?).map_err(|e| Error::Invalid(e.to_string()))?;
    let a = text.find("\"a\"");
    assert!(a.is_some() && a < text.find("\"b\""), "attributes are written with sorted keys:\n{text}");
    Ok(())
}

#[test]
fn group_round_trip() -> Result<(), Error> {
    let bytes = group_bytes(&json!({"x": 1}))?;
    assert_eq!(group_attributes(&bytes)?, json!({"x": 1}));
    let array_document = meta(&[2], &[2], DataType::U8).to_bytes()?;
    assert!(matches!(group_attributes(&array_document), Err(Error::Invalid(_))));
    Ok(())
}
