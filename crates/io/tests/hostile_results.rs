//! Hostile packed results: an array that declares more than the file holds is refused or dropped within the read
//! budget and in under two seconds; an array no reader asks for is a note; a ZIP whose entries are reordered is not
//! damage.

use std::io::{Read, Write};
use std::time::{Duration, Instant};

use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, Reference, StopReason};
use fieldcraft_io::results::{Solved, StoredRef};
use fieldcraft_io::rstore::step_id;
use fieldcraft_io::store::pack_digest;
use fieldcraft_io::{Extras, Geometry, JournalHeader, ModelFile, View, read, write_with};
use fieldcraft_model::Model;
use serde_json::{Value, json};

/// The longest a hostile file may take to open.
const OPEN_LIMIT: Duration = Duration::from_secs(2);
const STEP: &str = "Flow";
const DEF: [u8; 32] = [7; 32];
/// Samples of every history in the test result.
const SAMPLES: usize = 4;

/// A frame over four cells, scaled by `seed`.
fn frame(time: f64, seed: f32) -> FvFrame {
    let n = 4;
    FvFrame {
        time,
        velocity: (0..n).map(|i| [seed + i as f32, 0.5 * i as f32, -seed]).collect(),
        pressure: (0..n).map(|i| 100.0 * seed + i as f32).collect(),
        vorticity: (0..n).map(|i| 0.25 - i as f32).collect(),
    }
}

/// A finite-volume result with four cells, three frames, two force groups, probes and two monitors.
fn flow() -> FvResult {
    let times = vec![0.0, 0.5, 1.0, 1.5];
    FvResult {
        step: STEP.into(),
        cells: vec![3, 7, 9, 12],
        nodes: vec![1, 2, 4, 5, 8, 10, 11, 13],
        frames: vec![frame(0.0, 1.0), frame(0.5, 2.0), frame(1.0, 3.0)],
        history: FvHistory {
            times: times.clone(),
            groups: vec![
                ForceGroup {
                    name: "Wall".into(),
                    about: [0.0, 0.0, 0.1],
                    forces: vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [0.5, -0.25, 0.0]],
                    moments: vec![[0.0, 0.0, 1.0]; SAMPLES],
                },
                ForceGroup {
                    name: "Inlet".into(),
                    about: [1.0, 2.0, 3.0],
                    forces: vec![[-1.0, 0.0, 0.0]; SAMPLES],
                    moments: vec![[0.0; 3]; SAMPLES],
                },
            ],
            probes: vec![
                ProbeHistory {
                    at: [1.0, 2.0, 3.0],
                    cell: Some(7),
                    velocity: vec![[0.25, 0.5, -0.75]; SAMPLES],
                    pressure: vec![1.5, -2.0, 0.0, 4.25],
                },
                ProbeHistory { at: [-5.0, 0.5, 9.0], cell: None, velocity: vec![[0.0; 3]; SAMPLES], pressure: vec![0.0; SAMPLES] },
            ],
        },
        reference: Some(Reference { density: 1.2, speed: 10.0, length: 1.0, depth: 0.5, drag: [1.0, 0.0, 0.0], lift: [0.0, 0.0, 1.0] }),
        stats: FvStats { cells: 4, steps: 3, dt: 1e-3, sound_speed: 340.0, mach: 0.03, line_bound: 1.5, sweeps: 4, backend: "cpu".into() },
        monitors: vec![
            MonitorSeries { id: "drag".into(), times: times.clone(), values: vec![1.0, 2.0, 1.5, 1.25] },
            MonitorSeries { id: "residual".into(), times: vec![0.5, 1.0], values: vec![1e-3, 2e-4] },
        ],
        warnings: vec!["a note".into()],
        stop: StopReason::Unstable { step: 3, detail: "pressure diverged".into() },
        normal: Some([0.0, 1.0, 0.0]),
        wall_cells: vec![3, 9],
    }
}

/// A `.fieldcraft` of an empty model holding the finite-volume result of step [`STEP`].
fn flow_file() -> Vec<u8> {
    let solved = Solved::FluidFv(Box::new(flow()));
    let refs = vec![(STEP, StoredRef { definition: DEF, result: solved.as_ref() })];
    let extras = Extras { results: refs, ..Default::default() };
    write_with(&Model::default(), &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &extras).unwrap()
}

/// The ZIP's entries in file order, with their bytes.
fn entries(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
    let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
    (0..zip.len())
        .map(|i| {
            let mut f = zip.by_index(i).unwrap();
            let mut b = Vec::new();
            f.read_to_end(&mut b).unwrap();
            (f.name().unwrap().to_string(), b)
        })
        .collect()
}

/// A stored ZIP of `entries`, in the order given.
fn package(entries: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut zip = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
    for (name, bytes) in entries {
        let options = zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored);
        zip.start_file(name.as_str(), options).unwrap();
        zip.write_all(bytes).unwrap();
    }
    zip.finish().unwrap().into_inner()
}

/// `entries` with the manifest replaced by `edit` applied to it.
fn with_manifest(entries: &[(String, Vec<u8>)], edit: impl Fn(&mut Value)) -> Vec<(String, Vec<u8>)> {
    let mut out = entries.to_vec();
    for (name, bytes) in out.iter_mut() {
        if name == "fieldcraft.json" {
            let mut manifest: Value = serde_json::from_slice(bytes).unwrap();
            edit(&mut manifest);
            *bytes = serde_json::to_vec_pretty(&manifest).unwrap();
        }
    }
    out
}

/// The `results/` entries of a file, with the prefix removed from their names.
fn results_entries(entries: &[(String, Vec<u8>)]) -> Vec<(String, Vec<u8>)> {
    entries.iter().filter_map(|(n, b)| n.strip_prefix("results/").map(|k| (k.to_string(), b.clone()))).collect()
}

/// `entries` with the `results/` entries replaced by `results` (keys in ascending order), and the manifest's aggregate
/// recomputed over them, so only what the test edits is wrong.
fn with_results_entries(entries: &[(String, Vec<u8>)], results: Vec<(String, Vec<u8>)>) -> Vec<(String, Vec<u8>)> {
    let digest = pack_digest(&results).unwrap();
    let mut out: Vec<(String, Vec<u8>)> = entries.iter().filter(|(n, _)| !n.starts_with("results/")).cloned().collect();
    out.extend(results.into_iter().map(|(k, b)| (format!("results/{k}"), b)));
    with_manifest(&out, |m| {
        m["parts"]["results/"] = json!({"bytes": digest.bytes, "sha256": digest.sha256, "entries": digest.entries});
    })
}

/// `entries` with the array at `path` of the step declaring `shape`, and (when `chunk` is given) `chunk` as its chunk
/// shape. With `drop_chunks` its chunks are removed, so every chunk reads as fill.
fn lie_about(entries: &[(String, Vec<u8>)], path: &str, shape: &[u64], chunk: Option<&[u64]>, drop_chunks: bool) -> Vec<(String, Vec<u8>)> {
    let array = format!("{}/{path}", step_id(STEP));
    let meta_key = format!("{array}/zarr.json");
    let chunk_prefix = format!("{array}/c/");
    let mut results = results_entries(entries);
    if drop_chunks {
        results.retain(|(k, _)| !k.starts_with(&chunk_prefix));
    }
    for (k, b) in results.iter_mut() {
        if *k == meta_key {
            let mut meta: Value = serde_json::from_slice(b).unwrap();
            meta["shape"] = json!(shape);
            if let Some(chunk) = chunk {
                meta["chunk_grid"]["configuration"]["chunk_shape"] = json!(chunk);
            }
            *b = serde_json::to_vec(&meta).unwrap();
        }
    }
    with_results_entries(entries, results)
}

/// The shape a huge history time column declares: 2^30 rows, none stored.
const HUGE: u64 = 1 << 30;

/// A column of the history table declaring 2^30 rows with its chunks removed opens in under two seconds, and the
/// step is dropped with a note (a read would need 8 GiB).
#[test]
fn history_time_shape_lie_is_refused_without_allocating() {
    let edited = lie_about(&entries(&flow_file()), "tables/history/time", &[HUGE], None, true);
    let started = Instant::now();
    let back: ModelFile = read(&package(&edited)).expect("the model opens");
    assert!(started.elapsed() < OPEN_LIMIT, "opened in {:?}", started.elapsed());
    assert!(back.results.is_empty());
    let note = back.results_note.expect("a note");
    assert!(note.contains(STEP), "{note}");
}

/// The same column with one-row chunks: the reader must not walk 2^30 missing chunks; it opens in under two seconds.
#[test]
fn one_row_chunks_on_a_huge_array_do_not_hang() {
    let edited = lie_about(&entries(&flow_file()), "tables/history/time", &[HUGE], Some(&[1]), true);
    let started = Instant::now();
    let back: ModelFile = read(&package(&edited)).expect("the model opens");
    assert!(started.elapsed() < OPEN_LIMIT, "opened in {:?}", started.elapsed());
    assert!(back.results.is_empty());
    let note = back.results_note.expect("a note");
    assert!(note.contains(STEP), "{note}");
}

/// A velocity field whose shape disagrees with its cell list is refused before any of it is read, naming the field.
#[test]
fn a_field_whose_shape_disagrees_with_its_entity_list_is_refused_before_reading() {
    // Four cells, three frames: the per-frame shape is [cells, 3], so [3, 8, 3] is two cells' worth too many.
    let edited = lie_about(&entries(&flow_file()), "frames/velocity", &[3, 8, 3], None, false);
    let back: ModelFile = read(&package(&edited)).expect("the model opens");
    assert!(back.results.is_empty());
    let note = back.results_note.expect("a note");
    assert!(note.contains("velocity"), "{note}");
}

/// An array of the step that no reader asks for is a note naming it, and the result still loads.
#[test]
fn unknown_arrays_become_a_note() {
    let all = entries(&flow_file());
    let time = format!("{}/tables/history/time", step_id(STEP));
    let extra = format!("{}/extra", step_id(STEP));
    let mut results = results_entries(&all);
    let copies: Vec<(String, Vec<u8>)> =
        results.iter().filter(|(k, _)| k.starts_with(&format!("{time}/"))).map(|(k, b)| (k.replacen(&time, &extra, 1), b.clone())).collect();
    assert!(!copies.is_empty());
    results.extend(copies);
    results.sort_by(|a, b| a.0.cmp(&b.0));
    let back: ModelFile = read(&package(&with_results_entries(&all, results))).unwrap();
    assert_eq!(back.results.len(), 1);
    let note = back.results_note.expect("a note");
    assert!(note.contains("extra"), "{note}");
}

/// The same entries in another ZIP order read the same: the aggregate counts the entries in key order.
#[test]
fn reordered_zip_is_not_damage() {
    let bytes = flow_file();
    let plain: ModelFile = read(&bytes).unwrap();
    let mut reversed = entries(&bytes);
    reversed.reverse();
    let back: ModelFile = read(&package(&reversed)).expect("a reordered package still opens");
    assert!(back.results_note.is_none(), "{:?}", back.results_note);
    assert_eq!(back.results.len(), plain.results.len());
    assert_eq!(back.results[0].result, plain.results[0].result);
    assert_eq!(back.results[0].definition, plain.results[0].definition);
}
