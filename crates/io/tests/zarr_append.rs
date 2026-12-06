//! Arrays that grow along axis 0: appends, flushes, reopen and finish, and a crash at every write.

use fieldcraft_io::Error;
use fieldcraft_io::store::{DirStore, Key, MemoryStore, ReadStore, WriteStore};
use fieldcraft_io::zarr::append::AppendArray;
use fieldcraft_io::zarr::array::{Array, from_f64};
use fieldcraft_io::zarr::codec::{Compressor, DataType, Pipeline};
use fieldcraft_io::zarr::meta::ArrayMeta;
use serde_json::Value;

type TestResult = Result<(), Error>;

/// A store budget no test reaches.
const BUDGET: u64 = 1 << 30;
/// Bytes of one f64 element.
const ELEM: usize = 8;
/// The canonical quiet NaN the fill value is written as, given explicitly so the sign bit is fixed.
const NAN64: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

fn meta(shape: &[u64], chunk_shape: &[u64]) -> ArrayMeta {
    ArrayMeta {
        shape: shape.to_vec(),
        chunk_shape: chunk_shape.to_vec(),
        data_type: DataType::F64,
        pipeline: Pipeline { keepbits: None, shuffle: true, compressor: Compressor::Zstd { level: 1 } },
        dimension_names: Vec::new(),
        attributes: Value::Null,
    }
}

/// `total` f64 elements, element `i` (C order) being `i * scale - 3`, as element bytes.
fn values(total: u64, scale: f64) -> Vec<u8> {
    from_f64(&(0..total).map(|i| i as f64 * scale - 3.0).collect::<Vec<f64>>())
}

/// The shape of the tests: 10 planned frames of 5 × 3 values, chunks of 3 frames × 2 × 3.
const SHAPE: [u64; 3] = [10, 5, 3];
const CHUNK: [u64; 3] = [3, 2, 3];
/// Bytes of one frame of `SHAPE`.
const FRAME: usize = 5 * 3 * ELEM;

/// A store that counts its writes and refuses the `fail_at`-th one, as a crash would.
struct Crashing<'a> {
    inner: &'a mut MemoryStore,
    writes: u64,
    fail_at: u64,
}

impl Crashing<'_> {
    fn tick(&mut self) -> TestResult {
        self.writes += 1;
        if self.writes == self.fail_at { Err(Error::Io("crash".into())) } else { Ok(()) }
    }
}

impl ReadStore for Crashing<'_> {
    fn get(&self, key: &Key, max: u64) -> fieldcraft_io::Result<Option<Vec<u8>>> {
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

impl WriteStore for Crashing<'_> {
    fn set(&mut self, key: &Key, value: &[u8]) -> TestResult {
        self.tick()?;
        self.inner.set(key, value)
    }

    fn set_new(&mut self, key: &Key, value: &[u8]) -> TestResult {
        self.tick()?;
        self.inner.set_new(key, value)
    }

    fn erase(&mut self, key: &Key) -> TestResult {
        self.tick()?;
        self.inner.erase(key)
    }

    fn erase_prefix(&mut self, prefix: &Key) -> TestResult {
        self.tick()?;
        self.inner.erase_prefix(prefix)
    }

    fn rename_prefix(&mut self, from: &Key, to: &Key) -> TestResult {
        self.tick()?;
        self.inner.rename_prefix(from, to)
    }
}

/// Appends the rounds of `source` (2, 3 and 2 frames, each followed by a flush) into the array created at
/// `prefix`, through a store that refuses write `fail_at`. Returns the rows the last successful flush made
/// durable and the writes the run made. A refused write stops the run, as a crash does.
fn run(store: &mut MemoryStore, prefix: &Key, source: &[u8], fail_at: u64) -> Result<(u64, u64), Error> {
    let mut arr = AppendArray::create(store, prefix, meta(&SHAPE, &CHUNK))?;
    let mut crashing = Crashing { inner: store, writes: 0, fail_at };
    let mut durable = 0;
    let mut from = 0;
    for frames in [2usize, 3, 2] {
        let to = from + frames;
        let round = arr.append(&mut crashing, &source[from * FRAME..to * FRAME]).and_then(|()| arr.flush(&mut crashing));
        match round {
            Ok(rows) => durable = rows,
            Err(Error::Io(_)) => break,
            Err(e) => return Err(e),
        }
        from = to;
    }
    Ok((durable, crashing.writes))
}

#[test]
fn append_one_at_a_time() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let src = values(10 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    for k in 0..10 {
        arr.append(&mut store, &src[k * FRAME..(k + 1) * FRAME])?;
        let durable = arr.flush(&mut store)?;
        assert_eq!(durable, k as u64 + 1);
        let read = Array::open(&store, &prefix)?.read_rows(0..durable, BUDGET)?;
        assert_eq!(read, src[..(k + 1) * FRAME].to_vec());
    }
    Ok(())
}

#[test]
fn unflushed_rows_invisible() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let src = values(10 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &src[..4 * FRAME])?;
    assert_eq!(arr.flush(&mut store)?, 4);
    arr.append(&mut store, &src[4 * FRAME..6 * FRAME])?;
    assert_eq!(arr.rows(), 6);
    let read = Array::open(&store, &prefix)?.read_rows(0..4, BUDGET)?;
    assert_eq!(read, src[..4 * FRAME].to_vec());
    Ok(())
}

#[test]
fn reopen_cuts_back() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let old = values(10 * 15, 0.25);
    let new = values(10 * 15, -0.5);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &old[..7 * FRAME])?;
    assert_eq!(arr.flush(&mut store)?, 7);
    let mut arr = AppendArray::reopen(&mut store, &prefix, 5, BUDGET)?;
    assert_eq!(arr.rows(), 5);
    arr.append(&mut store, &new[..3 * FRAME])?;
    assert_eq!(arr.flush(&mut store)?, 8);
    let read = Array::open(&store, &prefix)?.read_rows(0..8, BUDGET)?;
    let expected = [&old[..5 * FRAME], &new[..3 * FRAME]].concat();
    assert_eq!(read, expected);
    Ok(())
}

#[test]
fn finish_trims() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let src = values(10 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &src[..6 * FRAME])?;
    let finished = arr.finish(&mut store)?;
    assert_eq!(finished.shape[0], 6);
    let array = Array::open(&store, &prefix)?;
    assert_eq!(array.meta().shape[0], 6);
    assert_eq!(array.read_rows(0..6, BUDGET)?, src[..6 * FRAME].to_vec());
    Ok(())
}

#[test]
fn kill_at_every_write() -> TestResult {
    let prefix = Key::new("step/frames")?;
    let src = values(7 * 15, 0.25);
    let total_frames = 7;

    let mut counting = MemoryStore::new(BUDGET);
    let (_, writes) = run(&mut counting, &prefix, &src, u64::MAX)?;
    assert!(writes > 0);

    for fail_at in 1..=writes {
        let mut store = MemoryStore::new(BUDGET);
        let (durable, _) = run(&mut store, &prefix, &src, fail_at)?;
        let durable_frames = durable as usize;
        let read = Array::open(&store, &prefix)?.read_rows(0..durable, BUDGET)?;
        assert_eq!(read, src[..durable_frames * FRAME].to_vec(), "crash at write {fail_at}");

        // Resuming from the durable count completes the array.
        let mut arr = AppendArray::reopen(&mut store, &prefix, durable, BUDGET)?;
        arr.append(&mut store, &src[durable_frames * FRAME..total_frames * FRAME])?;
        let done = arr.flush(&mut store)?;
        assert_eq!(done, total_frames as u64, "resume after a crash at write {fail_at}");
        let read = Array::open(&store, &prefix)?.read_rows(0..done, BUDGET)?;
        assert_eq!(read, src, "resume after a crash at write {fail_at}");
    }
    Ok(())
}

#[test]
fn elision() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let nan = from_f64(&vec![NAN64; 4 * 15]);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &nan)?;
    assert_eq!(arr.flush(&mut store)?, 4);
    let grid = meta(&SHAPE, &CHUNK).grid();
    for r in 0..grid[0] {
        for j in 0..grid[1] {
            for k in 0..grid[2] {
                let chunk = meta(&SHAPE, &CHUNK).chunk_key(&[r, j, k])?;
                assert_eq!(store.len(&prefix.join(&chunk)?)?, None, "chunk {chunk} of all-NaN rows is written");
            }
        }
    }
    assert_eq!(Array::open(&store, &prefix)?.read_rows(0..4, BUDGET)?, nan);
    Ok(())
}

#[test]
fn past_planned() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let src = values(11 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &src[..10 * FRAME])?;
    assert!(matches!(arr.append(&mut store, &src[10 * FRAME..]), Err(Error::Limit(_))));
    assert_eq!(arr.rows(), 10);
    Ok(())
}

#[test]
fn reopen_past_planned() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    assert!(matches!(AppendArray::reopen(&mut store, &prefix, 11, BUDGET), Err(Error::Invalid(_))));
    Ok(())
}

/// Reading back a partial chunk-row on reopen stays within the caller's cap.
#[test]
fn reopen_respects_its_cap() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let prefix = Key::new("step/frames")?;
    let src = values(10 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &src[..5 * FRAME])?;
    arr.flush(&mut store)?;
    // Row 5 is the third of chunk-row 1: two rows (rows 3 and 4) are read back.
    assert!(matches!(AppendArray::reopen(&mut store, &prefix, 5, 2 * FRAME as u64 - 1), Err(Error::Limit(_))));
    assert_eq!(AppendArray::reopen(&mut store, &prefix, 5, 2 * FRAME as u64)?.rows(), 5);
    Ok(())
}

/// A crash part way through a non-atomic `set_new` leaves a torn chunk that no durable row touches: the
/// durable rows still read, and resuming from them rewrites the torn chunk.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn torn_new_chunk_on_disk() -> TestResult {
    let root = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("append-torn-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).map_err(|e| Error::Io(e.to_string()))?;
    let mut store = DirStore::open(&root)?;
    let prefix = Key::new("step/frames")?;
    let src = values(10 * 15, 0.25);
    let mut arr = AppendArray::create(&mut store, &prefix, meta(&SHAPE, &CHUNK))?;
    arr.append(&mut store, &src[..4 * FRAME])?;
    assert_eq!(arr.flush(&mut store)?, 4);
    // Chunk-row 2 (rows 6..9) holds no durable row; a torn first write leaves a few bytes there.
    let torn = prefix.join("c/2/0/0")?;
    std::fs::create_dir_all(root.join("step/frames/c/2/0")).map_err(|e| Error::Io(e.to_string()))?;
    std::fs::write(root.join(torn.as_str()), [0x28, 0xb5]).map_err(|e| Error::Io(e.to_string()))?;

    assert_eq!(Array::open(&store, &prefix)?.read_rows(0..4, BUDGET)?, src[..4 * FRAME].to_vec());
    let mut arr = AppendArray::reopen(&mut store, &prefix, 4, BUDGET)?;
    arr.append(&mut store, &src[4 * FRAME..])?;
    assert_eq!(arr.flush(&mut store)?, 10);
    assert_eq!(Array::open(&store, &prefix)?.read_rows(0..10, BUDGET)?, src);
    let _ = std::fs::remove_dir_all(&root);
    Ok(())
}
