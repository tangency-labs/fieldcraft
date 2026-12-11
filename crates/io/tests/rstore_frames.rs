//! Frame sets: framed fields written as frames arrive, the commit rule, crash recovery and the readers' checks.

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::{ENTITY_CHUNK, Encoding, FrameData, FrameSetWriter, MAX_FRAMES, StepReader, StepWriter};
use fieldcraft_io::store::{DirStore, Key, MemoryStore, ReadStore, WriteStore};
use fieldcraft_io::zarr::array::{Array, to_f64};
use fieldcraft_io::zarr::codec::DataType;
use serde_json::json;

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-test";
const SET: &str = "frames";
const AXIS: &str = "time";
/// Frames the kill and resume tests write.
const FRAMES: u64 = 3;

type TestResult = Result<(), Error>;

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

/// The values of frame `k`, one vector per field of `declare_all`.
struct Frame {
    time: f64,
    u: Vec<f64>,
    p: Vec<f32>,
    zr: Vec<f64>,
    zi: Vec<f64>,
    flag: Vec<bool>,
    g: Vec<f64>,
    s: Vec<f64>,
}

fn source(k: u64) -> Frame {
    let base = k as f64 * 100.0;
    Frame {
        time: k as f64 * 0.5,
        u: (0..9).map(|i| base + f64::from(i)).collect(),
        p: vec![k as f32, k as f32 + 0.5],
        zr: vec![base, base + 1.0, base + 2.0],
        zi: vec![-base, -base - 1.0, -base - 2.0],
        flag: vec![k.is_multiple_of(2), true],
        g: (0..8).map(|i| base * 2.0 + f64::from(i)).collect(),
        s: vec![base + 0.25, base + 0.5, base + 0.75],
    }
}

/// The six fields of the test set, declared in this order.
fn declare_all<S: WriteStore + ?Sized>(f: &mut FrameSetWriter, store: &mut S) -> TestResult {
    f.declare(store, "u", DataType::F64, "nodes", 3, Some("length"), Encoding::LOSSLESS)?;
    f.declare(store, "p", DataType::F32, "elements", 1, None, Encoding::LOSSLESS)?;
    f.declare(store, "zr", DataType::C128, "nodes", 1, None, Encoding::LOSSLESS)?;
    f.declare(store, "flag", DataType::Bool, "elements", 1, None, Encoding::LOSSLESS)?;
    f.declare_grid(store, "g", DataType::F64, [2, 2, 2], 1, None, Encoding::LOSSLESS)?;
    f.declare(store, "s", DataType::F64, "nodes", 1, None, Encoding { single: true, ..Encoding::LOSSLESS })?;
    Ok(())
}

fn push_frame<S: WriteStore + ?Sized>(f: &mut FrameSetWriter, store: &mut S, src: &Frame) -> TestResult {
    f.push(
        store,
        src.time,
        &[
            FrameData::F64(&src.u),
            FrameData::F32(&src.p),
            FrameData::C128 { re: &src.zr, im: &src.zi },
            FrameData::Bool(&src.flag),
            FrameData::F64(&src.g),
            FrameData::F64(&src.s),
        ],
    )?;
    Ok(())
}

/// A step with its two entity lists, the frame set declared, and the empty head committed.
fn prelude<S: WriteStore + ?Sized>(store: &mut S, planned: u64) -> Result<(StepWriter, FrameSetWriter), Error> {
    let mut w = StepWriter::create(store, key(STEP)?)?;
    w.labels(store, "nodes", &[1, 2, 5])?;
    w.labels(store, "elements", &[10, 11])?;
    let mut f = w.frames(store, SET, AXIS, planned)?;
    declare_all(&mut f, store)?;
    w.commit(store, &json!({"k": 1}), &[])?;
    Ok((w, f))
}

/// The writes of the scenario, each round one push, one flush and one commit.
fn scenario<S: WriteStore + ?Sized>(store: &mut S) -> TestResult {
    let (mut w, mut f) = prelude(store, FRAMES)?;
    for k in 0..FRAMES {
        push_frame(&mut f, store, &source(k))?;
        let durable = f.flush(store)?;
        w.commit(store, &json!({"k": 1}), &[(SET, durable)])?;
    }
    Ok(())
}

/// A store that fails the write numbered `fail_at` (1-based) and performs no write from then on at that index.
struct FailStore {
    inner: MemoryStore,
    writes: usize,
    fail_at: Option<usize>,
}

impl FailStore {
    fn new(fail_at: Option<usize>) -> FailStore {
        FailStore { inner: MemoryStore::new(BUDGET), writes: 0, fail_at }
    }

    fn write_step(&mut self) -> Result<(), Error> {
        self.writes += 1;
        if self.fail_at == Some(self.writes) { Err(Error::Io("injected failure".into())) } else { Ok(()) }
    }
}

impl ReadStore for FailStore {
    fn get(&self, key: &Key, max: u64) -> Result<Option<Vec<u8>>, Error> {
        self.inner.get(key, max)
    }
    fn get_range(&self, key: &Key, offset: u64, len: u64) -> Result<Option<Vec<u8>>, Error> {
        self.inner.get_range(key, offset, len)
    }
    fn len(&self, key: &Key) -> Result<Option<u64>, Error> {
        self.inner.len(key)
    }
    fn list_dir(&self, prefix: Option<&Key>) -> Result<Vec<String>, Error> {
        self.inner.list_dir(prefix)
    }
}

impl WriteStore for FailStore {
    fn set(&mut self, key: &Key, value: &[u8]) -> Result<(), Error> {
        self.write_step()?;
        self.inner.set(key, value)
    }
    fn set_new(&mut self, key: &Key, value: &[u8]) -> Result<(), Error> {
        self.write_step()?;
        self.inner.set_new(key, value)
    }
    fn erase(&mut self, key: &Key) -> Result<(), Error> {
        self.write_step()?;
        self.inner.erase(key)
    }
    fn erase_prefix(&mut self, prefix: &Key) -> Result<(), Error> {
        self.write_step()?;
        self.inner.erase_prefix(prefix)
    }
    fn rename_prefix(&mut self, from: &Key, to: &Key) -> Result<(), Error> {
        self.write_step()?;
        self.inner.rename_prefix(from, to)
    }
}

/// Each chunk follows the frame rule: frames per chunk from FRAME_CHUNK_BYTES, capped at the planned frames;
/// a lattice chunk holds one frame and at most GRID_CHUNK cells per axis.
#[test]
fn chunks_follow_the_frame_rule() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "small", &[1, 2, 3])?;
    let wide: Vec<u32> = (1..=10_000).collect();
    w.labels(&mut store, "wide", &wide)?;
    let huge: Vec<u32> = (1..=(ENTITY_CHUNK as u32 + 10)).collect();
    w.labels(&mut store, "huge", &huge)?;
    let mut f = w.frames(&mut store, SET, AXIS, 1000)?;
    f.declare(&mut store, "small", DataType::F64, "small", 3, None, Encoding::LOSSLESS)?;
    f.declare(&mut store, "wide", DataType::F64, "wide", 3, None, Encoding::LOSSLESS)?;
    f.declare(&mut store, "huge", DataType::F64, "huge", 3, None, Encoding::LOSSLESS)?;
    f.declare_grid(&mut store, "lattice", DataType::F32, [70, 2, 2], 1, None, Encoding::LOSSLESS)?;
    f.declare_grid(&mut store, "vector", DataType::F64, [2, 2, 2], 3, None, Encoding::LOSSLESS)?;
    let chunk = |name: &str| -> Result<Vec<u64>, Error> { Ok(Array::open(&store, &key(STEP)?.join(SET)?.join(name)?)?.meta().chunk_shape.clone()) };
    // 3 × 3 × 8 bytes per frame: 4 MiB / 72 is far above the 1000 planned frames, so the planned count caps it.
    assert_eq!(chunk("small")?, vec![1000, 3, 3]);
    // 10,000 rows × 3 × 8 bytes = 240,000 B per frame: 4 MiB / 240,000 = 17 frames per chunk.
    assert_eq!(chunk("wide")?, vec![17, 10_000, 3]);
    // 262,144 rows × 3 × 8 bytes is 6 MiB, over the frame chunk budget: one frame per chunk.
    assert_eq!(chunk("huge")?, vec![1, ENTITY_CHUNK, 3]);
    assert_eq!(chunk("lattice")?, vec![1, 64, 2, 2]);
    assert_eq!(chunk("vector")?, vec![1, 2, 2, 2, 3]);
    Ok(())
}

/// A planned count of 0, or above MAX_FRAMES, is refused before anything is written.
#[test]
fn planned_frames_are_checked() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    assert!(matches!(w.frames(&mut store, SET, AXIS, 0), Err(Error::Invalid(_))));
    assert!(matches!(w.frames(&mut store, SET, AXIS, MAX_FRAMES + 1), Err(Error::Limit(_))));
    Ok(())
}

/// Frames pushed but not flushed and committed are invisible: a fresh reader sees the committed count.
#[test]
fn uncommitted_frames_are_not_read() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let (mut w, mut f) = prelude(&mut store, 5)?;
    push_frame(&mut f, &mut store, &source(0))?;
    push_frame(&mut f, &mut store, &source(1))?;
    let durable = f.flush(&mut store)?;
    assert_eq!(durable, 2);
    w.commit(&mut store, &json!({"k": 2}), &[(SET, durable)])?;
    push_frame(&mut f, &mut store, &source(2))?;

    let budget = ReadBudget::new(BUDGET);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.frames(SET), 2);
    assert_eq!(r.axis(SET)?, vec![0.0, 0.5]);
    let mut out = Vec::new();
    r.frame_f64(SET, "u", 1, &mut out)?;
    assert_eq!(out, source(1).u);
    match r.frame_f64(SET, "u", 2, &mut out) {
        Err(Error::Invalid(message)) => assert!(message.contains("frame 2 of 2 committed"), "{message}"),
        other => panic!("expected a refusal past the committed frames, got {other:?}"),
    }
    Ok(())
}

/// A failure at every write of the scenario leaves a readable prefix of 0..=FRAMES committed frames, equal to
/// the source; resuming from it and pushing the rest gives the full source.
#[test]
fn a_failure_at_every_write_keeps_a_valid_prefix() -> TestResult {
    let mut clean = FailStore::new(None);
    prelude(&mut clean, FRAMES)?;
    let prelude_writes = clean.writes;
    let mut counted = FailStore::new(None);
    scenario(&mut counted)?;
    let total = counted.writes;
    assert!(total > prelude_writes);

    for n in 1..=total {
        let mut store = FailStore::new(Some(n));
        assert!(scenario(&mut store).is_err(), "write {n} of {total} should fail");
        let budget = ReadBudget::new(BUDGET);
        let opened = StepReader::open(&store, key(STEP)?, &budget);
        let r = match opened {
            Err(_) => {
                assert!(n <= prelude_writes, "write {n} is after the first commit, yet the step does not open");
                continue;
            }
            Ok(r) => r,
        };
        let committed = r.frames(SET);
        assert!(committed <= FRAMES, "write {n}: {committed} frames committed");
        let axis = r.axis(SET)?;
        assert_eq!(axis.len() as u64, committed);
        for i in 0..committed {
            let mut out = Vec::new();
            r.frame_f64(SET, "u", i, &mut out)?;
            assert_eq!(out, source(i).u, "write {n}: frame {i}");
        }
        drop(r);

        let mut f = FrameSetWriter::reopen(&mut store, &key(STEP)?, SET, committed, BUDGET)?;
        for k in committed..FRAMES {
            push_frame(&mut f, &mut store, &source(k))?;
        }
        f.flush(&mut store)?;
        let full = Array::open(&store, &key(STEP)?.join(SET)?.join("u")?)?.read_rows(0..FRAMES, BUDGET)?;
        let expected: Vec<f64> = (0..FRAMES).flat_map(|k| source(k).u).collect();
        assert_eq!(to_f64(&full)?, expected, "write {n}: resumed");
    }
    Ok(())
}

/// A torn chunk that no committed frame touches does not change the committed frames, and resuming rewrites it.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn torn_chunk_on_disk_is_rewritten() -> TestResult {
    let root = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("rstore-frames-torn");
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).map_err(|e| Error::Io(e.to_string()))?;
    let mut store = DirStore::open(&root)?;
    let (mut w, mut f) = prelude(&mut store, 6)?;
    for k in 0..2 {
        push_frame(&mut f, &mut store, &source(k))?;
    }
    let durable = f.flush(&mut store)?;
    w.commit(&mut store, &json!({"k": 2}), &[(SET, durable)])?;

    // The lattice field has one frame per chunk: the chunk of frame 3 holds no committed frame.
    let torn = root.join("s-test/frames/g/c/3/0/0/0");
    std::fs::create_dir_all(torn.parent().ok_or_else(|| Error::Io("no folder".into()))?).map_err(|e| Error::Io(e.to_string()))?;
    std::fs::write(&torn, [0x28, 0xb5]).map_err(|e| Error::Io(e.to_string()))?;

    let reopened = DirStore::open(&root)?;
    let budget = ReadBudget::new(BUDGET);
    let r = StepReader::open(&reopened, key(STEP)?, &budget)?;
    assert_eq!(r.frames(SET), 2);
    let mut out = Vec::new();
    r.frame_f64(SET, "g", 1, &mut out)?;
    assert_eq!(out, source(1).g);
    drop(r);

    let mut f = FrameSetWriter::reopen(&mut store, &key(STEP)?, SET, 2, BUDGET)?;
    for k in 2..4 {
        push_frame(&mut f, &mut store, &source(k))?;
    }
    f.flush(&mut store)?;
    let full = Array::open(&store, &key(STEP)?.join(SET)?.join("g")?)?.read_rows(0..4, BUDGET)?;
    let expected: Vec<f64> = (0..4).flat_map(|k| source(k).g).collect();
    assert_eq!(to_f64(&full)?, expected);
    let _ = std::fs::remove_dir_all(&root);
    Ok(())
}

/// A push with a wrong length, a wrong type or a NaN axis is refused and pushes nothing.
#[test]
fn bad_frames_push_nothing() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let (mut w, mut f) = prelude(&mut store, 5)?;
    let src = source(0);
    let short = &src.u[..8];
    let short_result = f.push(
        &mut store,
        0.0,
        &[
            FrameData::F64(short),
            FrameData::F32(&src.p),
            FrameData::C128 { re: &src.zr, im: &src.zi },
            FrameData::Bool(&src.flag),
            FrameData::F64(&src.g),
            FrameData::F64(&src.s),
        ],
    );
    assert!(matches!(short_result, Err(Error::Invalid(_))));
    let mistyped = f.push(
        &mut store,
        0.0,
        &[
            FrameData::F32(&[0.0; 9]),
            FrameData::F32(&src.p),
            FrameData::C128 { re: &src.zr, im: &src.zi },
            FrameData::Bool(&src.flag),
            FrameData::F64(&src.g),
            FrameData::F64(&src.s),
        ],
    );
    assert!(matches!(mistyped, Err(Error::Invalid(_))));
    assert!(matches!(f.push(&mut store, f64::NAN, &[]), Err(Error::Invalid(_))));
    assert_eq!(f.flush(&mut store)?, 0);
    push_frame(&mut f, &mut store, &src)?;
    assert_eq!(f.flush(&mut store)?, 1);
    w.commit(&mut store, &json!({"k": 3}), &[(SET, 1)])?;
    let budget = ReadBudget::new(BUDGET);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.axis(SET)?, vec![0.0]);
    Ok(())
}

/// A push past the planned frames is `Error::Limit`.
#[test]
fn a_full_set_refuses_more_frames() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let (_w, mut f) = prelude(&mut store, 1)?;
    push_frame(&mut f, &mut store, &source(0))?;
    assert!(matches!(push_frame(&mut f, &mut store, &source(1)), Err(Error::Limit(_))));
    Ok(())
}

/// A field declared over an unknown list, or under a name already taken, is refused.
#[test]
fn declarations_are_checked() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1, 2])?;
    let mut f = w.frames(&mut store, SET, AXIS, 4)?;
    assert!(matches!(f.declare(&mut store, "u", DataType::F64, "cells", 1, None, Encoding::LOSSLESS), Err(Error::Invalid(_))));
    f.declare(&mut store, "u", DataType::F64, "nodes", 1, None, Encoding::LOSSLESS)?;
    assert!(matches!(f.declare(&mut store, "u", DataType::F64, "nodes", 1, None, Encoding::LOSSLESS), Err(Error::Invalid(_))));
    assert!(matches!(f.declare(&mut store, AXIS, DataType::F64, "nodes", 1, None, Encoding::LOSSLESS), Err(Error::Invalid(_))));
    Ok(())
}

/// Every framed type reads back through its own reader; a reader of another type is refused.
#[test]
fn every_type_reads_back() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let (mut w, mut f) = prelude(&mut store, 4)?;
    for k in 0..2 {
        push_frame(&mut f, &mut store, &source(k))?;
    }
    let durable = f.flush(&mut store)?;
    w.commit(&mut store, &json!({"k": 1}), &[(SET, durable)])?;
    let budget = ReadBudget::new(BUDGET);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    let src = source(1);

    let mut p = Vec::new();
    r.frame_f32(SET, "p", 1, &mut p)?;
    assert_eq!(p, src.p);
    let mut p64 = Vec::new();
    r.frame_f64(SET, "p", 1, &mut p64)?;
    assert_eq!(p64, src.p.iter().map(|&v| f64::from(v)).collect::<Vec<f64>>());
    let (mut re, mut im) = (Vec::new(), Vec::new());
    r.frame_c128(SET, "zr", 1, &mut re, &mut im)?;
    assert_eq!((re, im), (src.zr.clone(), src.zi.clone()));
    let mut flag = Vec::new();
    r.frame_bool(SET, "flag", 1, &mut flag)?;
    assert_eq!(flag, src.flag);
    let mut s = Vec::new();
    r.frame_f64(SET, "s", 1, &mut s)?;
    assert_eq!(s, src.s);
    let mut g = Vec::new();
    r.frame_f64(SET, "g", 1, &mut g)?;
    assert_eq!(g, src.g);
    assert!(matches!(r.frame_f32(SET, "u", 1, &mut p), Err(Error::Invalid(_))));
    Ok(())
}

/// The reader's frame set is absent: no axis, no frames.
#[test]
fn an_absent_set_has_no_frames() -> TestResult {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.commit(&mut store, &json!({"k": 1}), &[])?;
    let budget = ReadBudget::new(BUDGET);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.frames(SET), 0);
    assert_eq!(r.axis(SET)?, Vec::<f64>::new());
    Ok(())
}

/// Frame-set arrays count against the step's array cap: the writer refuses exactly where the reader would.
#[test]
fn frame_arrays_count_against_the_step_cap() -> Result<(), Error> {
    use fieldcraft_io::rstore::MAX_ARRAYS;
    let mut store = MemoryStore::new(1 << 30);
    let prefix = key("s-cap")?;
    let mut w = StepWriter::create(&mut store, prefix.clone())?;
    w.labels(&mut store, "nodes", &[1])?;
    let mut set = w.frames(&mut store, "frames", "time", 1)?;
    // nodes and the axis hold 2; fill the step to the cap with framed fields and columns.
    for i in 0..10 {
        set.declare(&mut store, &format!("f{i}"), DataType::F64, "nodes", 1, None, Encoding::LOSSLESS)?;
    }
    for i in 0..MAX_ARRAYS - 12 {
        w.column_u32(&mut store, "t", &format!("c{i}"), &[1])?;
    }
    assert!(matches!(w.column_u32(&mut store, "t", "over", &[1]), Err(Error::Limit(_))), "the step is full");
    assert!(
        matches!(set.declare(&mut store, "over", DataType::F64, "nodes", 1, None, Encoding::LOSSLESS), Err(Error::Limit(_))),
        "a frame set of a full step takes no field"
    );
    w.commit(&mut store, &json!({}), &[("frames", 0)])?;
    StepReader::open(&store, prefix, &ReadBudget::new(u64::MAX))?;
    Ok(())
}
