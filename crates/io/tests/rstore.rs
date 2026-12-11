//! The results layout: the root index, step groups, fields, tables, text, and the reader's checks.

use std::path::Path;

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::{
    ENTITY_CHUNK, Encoding, MAX_ARRAYS, Root, STORE_VERSION, State, StepEntry, StepReader, StepWriter, TABLE_CHUNK, step_id,
};
use fieldcraft_io::store::{DirStore, Key, MemoryStore, ReadStore, WriteStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_io::zarr::codec::{Compressor, DataType, Pipeline};
use fieldcraft_io::zarr::meta::{ArrayMeta, MAX_META_BYTES, group_attributes, group_bytes};
use serde_json::{Value, json};

const BUDGET: u64 = 1 << 30;
const DEFINITION: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
const STEP: &str = "s-test";

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

fn lossless() -> Pipeline {
    Pipeline { keepbits: None, shuffle: true, compressor: Compressor::Gzip { level: 6 } }
}

fn raw_meta(shape: &[u64], data_type: DataType, role: &str, on: Option<&str>) -> ArrayMeta {
    let mut fc = json!({"role": role});
    if let Some(on) = on {
        fc["on"] = json!(on);
    }
    ArrayMeta {
        shape: shape.to_vec(),
        chunk_shape: shape.iter().map(|&n| n.max(1)).collect(),
        data_type,
        pipeline: lossless(),
        dimension_names: Vec::new(),
        attributes: json!({"fieldcraft": fc}),
    }
}

/// A committed step with every kind of member.
fn fixture(store: &mut MemoryStore) -> Result<(), Error> {
    let mut w = StepWriter::create(store, key(STEP)?)?;
    w.labels(store, "nodes", &[1, 2, 5])?;
    w.labels(store, "elements", &[10, 11])?;
    w.support(store, "reaction", "nodes", &[0, 2])?;
    let displacement: Vec<f64> = (0..9).map(|i| f64::from(i) * 0.1).collect();
    w.field_f64(store, "displacement", "nodes", 3, Some("length"), &displacement, Encoding::LOSSLESS)?;
    let single = Encoding { single: true, ..Encoding::LOSSLESS };
    w.field_f64(store, "von_mises", "nodes", 1, Some("pressure"), &[0.1, 2.5, 0.125], single)?;
    w.field_c128(store, "modal", "nodes", 1, None, &[1.0, 2.0, 3.0], &[0.5, 0.25, 0.0], Encoding::LOSSLESS)?;
    w.field_bool(store, "failed", "elements", &[false, true])?;
    w.column_u32(store, "elements", "label", &[10, 11])?;
    w.column_f64(store, "elements", "volume", 1, &[0.5, 0.25])?;
    let nodal: Vec<f64> = (0..12).map(f64::from).collect();
    w.column_f64(store, "elements", "nodal", 6, &nodal)?;
    w.ragged_f64(store, "ip", 6, &[0, 1, 3], &(0..18).map(f64::from).collect::<Vec<_>>())?;
    w.ragged_u32(store, "groups", &[0, 2, 3], &[7, 8, 9])?;
    w.strings(store, "warnings", &["a".to_string(), String::new(), "ünïcode".to_string()])?;
    w.strings(store, "tables/elements/names", &["x".to_string(), "y".to_string()])?;
    w.commit(store, &json!({"stats": {"max": 2.5}, "warnings": 0}), &[])
}

#[test]
fn round_trip_static_like() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    fixture(&mut store)?;
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.head(), &json!({"stats": {"max": 2.5}, "warnings": 0}));
    assert_eq!(r.labels("nodes")?, vec![1, 2, 5]);
    assert_eq!(r.labels("elements")?, vec![10, 11]);
    assert_eq!(r.support("reaction")?, vec![0, 2]);
    let displacement: Vec<f64> = (0..9).map(|i| f64::from(i) * 0.1).collect();
    assert_eq!(r.field_f64("displacement", "nodes", 3)?, displacement);
    let von: Vec<f64> = [0.1f64, 2.5, 0.125].iter().map(|&v| v as f32 as f64).collect();
    assert_eq!(r.field_f64("von_mises", "nodes", 1)?, von);
    assert_eq!(r.field_c128("modal", "nodes", 1)?, (vec![1.0, 2.0, 3.0], vec![0.5, 0.25, 0.0]));
    assert_eq!(r.field_bool("failed", "elements")?, vec![false, true]);
    assert_eq!(r.column_u32("elements", "label")?, vec![10, 11]);
    assert_eq!(r.column_f64("elements", "volume", 1)?, vec![0.5, 0.25]);
    assert_eq!(r.column_f64("elements", "nodal", 6)?, (0..12).map(f64::from).collect::<Vec<_>>());
    assert_eq!(r.ragged_f64("ip", 6)?, (vec![0, 1, 3], (0..18).map(f64::from).collect::<Vec<_>>()));
    assert_eq!(r.ragged_u32("groups")?, (vec![0, 2, 3], vec![7, 8, 9]));
    assert_eq!(r.strings("warnings")?, vec!["a".to_string(), String::new(), "ünïcode".to_string()]);
    assert_eq!(r.strings("tables/elements/names")?, vec!["x".to_string(), "y".to_string()]);
    assert!(r.unread()?.is_empty());
    Ok(())
}

#[test]
fn chunk_shapes_follow_the_rule() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let n = ENTITY_CHUNK as u32 + 1;
    w.labels(&mut store, "nodes", &(1..=n).collect::<Vec<u32>>())?;
    w.field_f64(&mut store, "scalar", "nodes", 1, None, &vec![0.5; n as usize], Encoding::LOSSLESS)?;
    let rows = ENTITY_CHUNK as usize + 1;
    w.field_f64(&mut store, "vec3", "nodes", 3, None, &vec![0.5; rows * 3], Encoding::LOSSLESS)?;
    w.column_u32(&mut store, "t", "c", &(0..=TABLE_CHUNK as u32).collect::<Vec<u32>>())?;
    w.commit(&mut store, &Value::Null, &[])?;
    let shape = |name: &str| -> Result<(Vec<u64>, Vec<u64>), Error> {
        let array = Array::open(&store, &key(&format!("{STEP}/{name}"))?)?;
        Ok((array.meta().shape.clone(), array.meta().chunk_shape.clone()))
    };
    assert_eq!(shape("nodes")?, (vec![n as u64], vec![ENTITY_CHUNK]));
    assert_eq!(shape("scalar")?, (vec![n as u64], vec![ENTITY_CHUNK]));
    assert_eq!(shape("vec3")?, (vec![rows as u64, 3], vec![ENTITY_CHUNK, 3]));
    assert_eq!(shape("tables/t/c")?, (vec![TABLE_CHUNK + 1], vec![TABLE_CHUNK]));
    let mut bad = StepWriter::create(&mut store, key("s-bad")?)?;
    bad.labels(&mut store, "nodes", &[1])?;
    assert!(matches!(bad.field_f64(&mut store, "z", "nodes", 0, None, &[], Encoding::LOSSLESS).err(), Some(Error::Invalid(_))));
    assert!(matches!(bad.field_f64(&mut store, "z", "nodes", 17, None, &[0.0; 17], Encoding::LOSSLESS).err(), Some(Error::Invalid(_))));
    Ok(())
}

#[test]
fn array_attributes_and_encoding() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1, 2])?;
    w.support(&mut store, "reaction", "nodes", &[1])?;
    let enc = Encoding { single: true, keepbits: Some(12), ..Encoding::LOSSLESS };
    w.field_f64(&mut store, "stress", "supports/reaction", 2, Some("pressure"), &[1.0, 2.0], enc)?;
    w.field_f64(&mut store, "plain", "nodes", 1, None, &[1.0, 2.0], Encoding::EXACT_RAW)?;
    w.commit(&mut store, &Value::Null, &[])?;
    let stress = Array::open(&store, &key(&format!("{STEP}/stress"))?)?;
    let meta = stress.meta();
    assert_eq!(meta.data_type, DataType::F32);
    assert_eq!(meta.pipeline.keepbits, Some(12));
    assert_eq!(meta.dimension_names, vec!["supports.reaction".to_string(), "component".to_string()]);
    assert_eq!(
        meta.attributes,
        json!({"fieldcraft": {"role": "field", "on": "supports/reaction", "quantity": "pressure", "components": 2, "solved": "float64"}})
    );
    let plain = Array::open(&store, &key(&format!("{STEP}/plain"))?)?;
    assert_eq!(plain.meta().pipeline, Pipeline { keepbits: None, shuffle: false, compressor: Compressor::None });
    assert_eq!(plain.meta().attributes, json!({"fieldcraft": {"role": "field", "on": "nodes", "components": 1}}));
    Ok(())
}

#[test]
fn lossy_state_fields_are_refused() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    let single = Encoding { single: true, ..Encoding::LOSSLESS };
    let keep = Encoding { keepbits: Some(8), ..Encoding::LOSSLESS };
    assert!(matches!(w.field_f64(&mut store, "state/u", "nodes", 1, None, &[1.0], single).err(), Some(Error::Invalid(_))));
    assert!(matches!(w.field_f64(&mut store, "checkpoints/x", "nodes", 1, None, &[1.0], keep).err(), Some(Error::Invalid(_))));
    w.field_f64(&mut store, "state/u", "nodes", 1, None, &[1.0], Encoding::LOSSLESS)?;
    let labels = Array::open(&store, &key(&format!("{STEP}/nodes"))?)?;
    assert_eq!(labels.meta().pipeline, lossless());
    Ok(())
}

#[test]
fn absent_reads_as_empty() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    w.commit(&mut store, &Value::Null, &[])?;
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert!(r.labels("missing")?.is_empty());
    assert!(r.support("missing")?.is_empty());
    assert!(r.field_f64("missing", "nodes", 1)?.is_empty());
    assert!(r.column_f64("t", "missing", 1)?.is_empty());
    assert!(r.column_u32("t", "missing")?.is_empty());
    assert_eq!(r.ragged_f64("missing", 1)?, (vec![], vec![]));
    assert!(r.strings("missing")?.is_empty());
    assert_eq!(r.frames("frames"), 0);
    Ok(())
}

#[test]
fn unread_names_unasked_arrays() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    fixture(&mut store)?;
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    r.field_f64("displacement", "nodes", 3)?;
    let unread = r.unread()?;
    assert!(!unread.contains(&"displacement".to_string()));
    assert!(unread.contains(&"von_mises".to_string()));
    assert!(unread.contains(&"tables/elements/label".to_string()));
    assert!(unread.contains(&"supports/reaction".to_string()));
    let mut sorted = unread.clone();
    sorted.sort();
    assert_eq!(unread, sorted);
    Ok(())
}

#[test]
fn reader_checks_hostile_layouts() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    fixture(&mut store)?;
    let f64s = |v: &[f64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    let u32s = |v: &[u32]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    let u64s = |v: &[u64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    // Length against `nodes` (3 rows).
    write_array(&mut store, &key(&format!("{STEP}/short"))?, &raw_meta(&[2], DataType::F64, "field", Some("nodes")), &f64s(&[1.0, 2.0]))?;
    // Labels out of order.
    write_array(&mut store, &key(&format!("{STEP}/unsorted"))?, &raw_meta(&[2], DataType::U32, "labels", None), &u32s(&[5, 2]))?;
    // A support row past `nodes`.
    write_array(&mut store, &key(&format!("{STEP}/supports/far"))?, &raw_meta(&[1], DataType::U32, "support", Some("nodes")), &u32s(&[9]))?;
    // Ragged offsets that do not start at 0.
    write_array(&mut store, &key(&format!("{STEP}/bad_offsets_offsets"))?, &raw_meta(&[2], DataType::U64, "ragged", None), &u64s(&[1, 2]))?;
    write_array(&mut store, &key(&format!("{STEP}/bad_offsets_values"))?, &raw_meta(&[2], DataType::F64, "ragged", None), &f64s(&[1.0, 2.0]))?;
    // Text that is not UTF-8.
    write_array(&mut store, &key(&format!("{STEP}/bad_text_offsets"))?, &raw_meta(&[2], DataType::U64, "text", None), &u64s(&[0, 1]))?;
    write_array(&mut store, &key(&format!("{STEP}/bad_text_values"))?, &raw_meta(&[1], DataType::U8, "text", None), &[0xffu8])?;
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert!(matches!(r.field_f64("short", "nodes", 1).err(), Some(Error::Invalid(_))));
    assert!(matches!(r.labels("unsorted").err(), Some(Error::Invalid(_))));
    assert!(matches!(r.support("far").err(), Some(Error::Invalid(_))));
    assert!(matches!(r.ragged_f64("bad_offsets", 1).err(), Some(Error::Invalid(_))));
    assert!(matches!(r.field_c128("displacement", "nodes", 3).err(), Some(Error::Invalid(_))));
    assert!(matches!(r.field_f64("displacement", "elements", 3).err(), Some(Error::Invalid(_))));
    assert!(matches!(r.strings("bad_text").err(), Some(Error::Invalid(_))));
    // A whole-array read over the caller's cap is refused before it is read.
    let budget = ReadBudget::new(8);
    let small = StepReader::open(&store, key(STEP)?, &budget)?;
    assert!(matches!(small.field_f64("displacement", "nodes", 3).err(), Some(Error::Limit(_))));
    Ok(())
}

#[test]
fn reader_refuses_too_many_arrays() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    for i in 0..MAX_ARRAYS - 1 {
        w.column_u32(&mut store, "t", &format!("c{i}"), &[1])?;
    }
    w.commit(&mut store, &Value::Null, &[])?;
    assert!(StepReader::open(&store, key(STEP)?, &ReadBudget::new(u64::MAX)).is_ok());
    write_array(&mut store, &key(&format!("{STEP}/extra"))?, &raw_meta(&[1], DataType::U32, "labels", None), &[1, 0, 0, 0])?;
    assert!(matches!(StepReader::open(&store, key(STEP)?, &ReadBudget::new(u64::MAX)).err(), Some(Error::Limit(_))));
    Ok(())
}

#[test]
fn writer_refuses_bad_input() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1, 2, 5])?;
    let refused = |r: Result<(), Error>| matches!(r.err(), Some(Error::Invalid(_)));
    assert!(refused(w.labels(&mut store, "nodes", &[1])));
    assert!(refused(w.labels(&mut store, "descending", &[2, 1])));
    assert!(refused(w.labels(&mut store, "state", &[1])));
    assert!(refused(w.labels(&mut store, "zarr.json", &[1])));
    assert!(refused(w.support(&mut store, "reaction", "nodes", &[3])));
    assert!(refused(w.support(&mut store, "reaction", "missing", &[0])));
    assert!(refused(w.field_f64(&mut store, "f", "missing", 1, None, &[1.0], Encoding::LOSSLESS)));
    assert!(refused(w.field_f64(&mut store, "f", "nodes", 2, None, &[1.0; 3], Encoding::LOSSLESS)));
    assert!(refused(w.ragged_f64(&mut store, "r", 1, &[1, 2], &[1.0, 2.0])));
    assert!(refused(w.ragged_f64(&mut store, "r", 1, &[0, 2], &[1.0])));
    assert!(refused(w.strings(&mut store, "tables/t", &["a".to_string()])));
    w.column_u32(&mut store, "t", "a", &[1, 2])?;
    assert!(refused(w.column_u32(&mut store, "t", "b", &[1])));
    Ok(())
}

#[test]
fn writer_refuses_too_many_arrays() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    for i in 0..=MAX_ARRAYS {
        let r = w.column_u32(&mut store, "t", &format!("c{i}"), &[1]);
        if i < MAX_ARRAYS {
            r?;
        } else {
            assert!(matches!(r.err(), Some(Error::Limit(_))));
        }
    }
    Ok(())
}

#[test]
fn root_round_trip_and_absent() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    assert_eq!(Root::read(&store)?, None);
    let mut root = Root { generator: "FieldCraft test".to_string(), ..Root::default() };
    root.steps.insert("Flow".to_string(), entry("Flow", State::Complete));
    root.running.insert("Flow".to_string(), entry("Flow", State::Running));
    root.write(&mut store)?;
    assert_eq!(Root::read(&store)?, Some(root));
    Ok(())
}

fn entry(name: &str, state: State) -> StepEntry {
    StepEntry { id: step_id(name), kind: "static".to_string(), schema: 1, definition: DEFINITION.to_string(), state }
}

#[test]
fn root_refuses_newer_results() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let doc = group_bytes(&json!({"fieldcraft": {"results": STORE_VERSION + 1, "generator": "FieldCraft 9.9", "steps": {}, "running": {}}}))?;
    store.set(&key("zarr.json")?, &doc)?;
    let expected = "these results were written by FieldCraft 9.9 (results 2); this FieldCraft reads results up to 1";
    assert_eq!(Root::read(&store).err(), Some(Error::Version(expected.to_string())));
    Ok(())
}

#[test]
fn root_checks_each_step() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut bad_name = Root::default();
    bad_name.steps.insert("Flow Name".to_string(), entry("Flow Name", State::Complete));
    assert!(matches!(bad_name.write(&mut store).err(), Some(Error::Invalid(_))));
    let mut bad_id = Root::default();
    let mut wrong = entry("Flow", State::Complete);
    wrong.id = "s-0000000000000000".to_string();
    bad_id.steps.insert("Flow".to_string(), wrong);
    assert!(matches!(bad_id.write(&mut store).err(), Some(Error::Invalid(_))));
    let mut bad_def = Root::default();
    let mut def = entry("Flow", State::Complete);
    def.definition = "XYZ".to_string();
    bad_def.steps.insert("Flow".to_string(), def);
    assert!(matches!(bad_def.write(&mut store).err(), Some(Error::Invalid(_))));
    let mut many = Root::default();
    for i in 0..=fieldcraft_io::results::MAX_STEPS {
        let name = format!("st{i}");
        many.steps.insert(name.clone(), entry(&name, State::Complete));
    }
    assert!(matches!(many.write(&mut store).err(), Some(Error::Limit(_))));
    let raw = group_bytes(&json!({"fieldcraft": {"results": 1, "generator": "g", "steps": {"Flow": {
        "id": step_id("Flow"), "kind": "static", "schema": 1, "definition": "XYZ", "state": "complete"}}, "running": {}}}))?;
    store.set(&key("zarr.json")?, &raw)?;
    assert!(matches!(Root::read(&store).err(), Some(Error::Invalid(_))));
    Ok(())
}

#[test]
fn head_over_the_cap_is_refused_and_previous_commit_reads() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    w.commit(&mut store, &json!({"n": 1}), &[])?;
    let huge = json!({"text": "x".repeat(MAX_META_BYTES as usize)});
    assert!(matches!(w.commit(&mut store, &huge, &[]).err(), Some(Error::Limit(_))));
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.head(), &json!({"n": 1}));
    Ok(())
}

#[test]
fn same_step_gives_same_bytes() -> Result<(), Error> {
    let mut a = MemoryStore::new(BUDGET);
    fixture(&mut a)?;
    let mut b = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut b, key(STEP)?)?;
    w.labels(&mut b, "nodes", &[1, 2, 5])?;
    w.labels(&mut b, "elements", &[10, 11])?;
    w.column_u32(&mut b, "elements", "label", &[10, 11])?;
    w.column_f64(&mut b, "elements", "volume", 1, &[0.5, 0.25])?;
    let nodal: Vec<f64> = (0..12).map(f64::from).collect();
    w.column_f64(&mut b, "elements", "nodal", 6, &nodal)?;
    w.strings(&mut b, "tables/elements/names", &["x".to_string(), "y".to_string()])?;
    w.ragged_u32(&mut b, "groups", &[0, 2, 3], &[7, 8, 9])?;
    w.ragged_f64(&mut b, "ip", 6, &[0, 1, 3], &(0..18).map(f64::from).collect::<Vec<_>>())?;
    w.strings(&mut b, "warnings", &["a".to_string(), String::new(), "ünïcode".to_string()])?;
    let displacement: Vec<f64> = (0..9).map(|i| f64::from(i) * 0.1).collect();
    w.field_bool(&mut b, "failed", "elements", &[false, true])?;
    w.field_c128(&mut b, "modal", "nodes", 1, None, &[1.0, 2.0, 3.0], &[0.5, 0.25, 0.0], Encoding::LOSSLESS)?;
    let single = Encoding { single: true, ..Encoding::LOSSLESS };
    w.field_f64(&mut b, "von_mises", "nodes", 1, Some("pressure"), &[0.1, 2.5, 0.125], single)?;
    w.field_f64(&mut b, "displacement", "nodes", 3, Some("length"), &displacement, Encoding::LOSSLESS)?;
    w.support(&mut b, "reaction", "nodes", &[0, 2])?;
    w.commit(&mut b, &json!({"stats": {"max": 2.5}, "warnings": 0}), &[])?;
    assert_eq!(a.into_sorted(), b.into_sorted());
    Ok(())
}

/// Walks the folders of the store: every folder that is not an array has a group document.
fn check_groups(store: &MemoryStore, folder: Option<&Key>) -> Result<(), Error> {
    for name in store.list_dir(folder)? {
        if name == "zarr.json" {
            continue;
        }
        let child = match folder {
            Some(f) => f.join(&name)?,
            None => key(&name)?,
        };
        let doc = store.get(&child.join("zarr.json")?, MAX_META_BYTES)?;
        let Some(doc) = doc else {
            return Err(Error::Invalid(format!("folder `{}` has no group document", child.as_str())));
        };
        let node: Value = serde_json::from_slice(&doc).map_err(|e| Error::Invalid(e.to_string()))?;
        if node.get("node_type").and_then(Value::as_str) == Some("array") {
            continue;
        }
        group_attributes(&doc)?;
        check_groups(store, Some(&child))?;
    }
    Ok(())
}

#[test]
fn every_folder_has_a_group_document() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    fixture(&mut store)?;
    check_groups(&store, None)
}

#[test]
fn array_and_group_paths_cannot_collide() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    w.field_f64(&mut store, "a", "nodes", 1, None, &[1.0], Encoding::LOSSLESS)?;
    assert!(matches!(w.field_f64(&mut store, "a/b", "nodes", 1, None, &[1.0], Encoding::LOSSLESS).err(), Some(Error::Invalid(_))));
    Ok(())
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn dir_round_trip() -> Result<(), Error> {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join("rstore-dir");
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).map_err(|e| Error::Io(e.to_string()))?;
    let mut store = DirStore::open(&root)?;
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1, 2])?;
    w.field_f64(&mut store, "d", "nodes", 1, None, &[0.5, 1.5], Encoding::LOSSLESS)?;
    w.commit(&mut store, &json!({"k": 1}), &[("frames", 3)])?;
    let reopened = DirStore::open(&root)?;
    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&reopened, key(STEP)?, &budget)?;
    assert_eq!(r.field_f64("d", "nodes", 1)?, vec![0.5, 1.5]);
    assert_eq!(r.frames("frames"), 3);
    assert_eq!(r.head(), &json!({"k": 1}));
    Ok(())
}

/// A ragged member of a table (one offset range per row) reads back, and the table's columns still read.
#[test]
fn table_with_a_ragged_member_round_trips() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.column_u32(&mut store, "elements", "label", &[10, 11])?;
    let points: Vec<f64> = (0..45).map(f64::from).collect();
    w.ragged_f64(&mut store, "tables/elements/points", 15, &[0, 1, 3], &points)?;
    w.ragged_u32(&mut store, "tables/elements/corners", &[0, 4, 8], &[1, 2, 3, 4, 5, 6, 7, 8])?;
    w.strings(&mut store, "tables/elements/kind", &["hex8".to_string(), "tet4".to_string()])?;
    // Three rows of offsets in a table of two rows is refused before anything is written.
    assert!(matches!(w.ragged_f64(&mut store, "tables/elements/nodal", 6, &[0, 1, 2, 3], &[0.0; 18]), Err(Error::Invalid(_))));
    w.commit(&mut store, &json!({}), &[])?;

    let budget = ReadBudget::new(u64::MAX);
    let r = StepReader::open(&store, key(STEP)?, &budget)?;
    assert_eq!(r.column_u32("elements", "label")?, vec![10, 11]);
    assert_eq!(r.ragged_f64("tables/elements/points", 15)?, (vec![0, 1, 3], points));
    assert_eq!(r.ragged_u32("tables/elements/corners")?, (vec![0, 4, 8], vec![1, 2, 3, 4, 5, 6, 7, 8]));
    assert_eq!(r.strings("tables/elements/kind")?, vec!["hex8".to_string(), "tet4".to_string()]);
    assert!(r.unread()?.is_empty());
    Ok(())
}

/// A field's quantity must be one the display system converts; any other name is refused.
#[test]
fn unknown_quantity_is_refused() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    w.labels(&mut store, "nodes", &[1])?;
    let r = w.field_f64(&mut store, "s", "nodes", 1, Some("stress"), &[1.0], Encoding::LOSSLESS);
    assert!(matches!(r, Err(Error::Invalid(_))), "`stress` is not a Quantity: {r:?}");
    w.field_f64(&mut store, "s", "nodes", 1, Some("pressure"), &[1.0], Encoding::LOSSLESS)?;
    Ok(())
}
