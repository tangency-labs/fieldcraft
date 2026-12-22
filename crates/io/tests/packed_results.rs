//! Results packed under `results/` in a `.fieldcraft` (format 7): one ZIP entry per store key, a manifest aggregate
//! over them, a step the reader cannot read is dropped with a note, and a format 6 file keeps its `results.bin`.

mod common;

use std::io::{Read, Write};

use fieldcraft_io::results::{Solved, StoredRef};
use fieldcraft_io::store::pack_digest;
use fieldcraft_io::{Error, Extras, FORMAT, Geometry, JournalHeader, ModelFile, View, read, sha256_hex, write_with};
use fieldcraft_model::{ElementKind, Model};
use fieldcraft_solver::{ElementStress, StaticResult, Stats, StepResult};
use serde_json::{Value, json};

fn static_result(step: &str) -> Solved {
    let element = |label: u32| ElementStress { label, kind: ElementKind::Hex8, points: Vec::new(), nodal: Vec::new(), plastic_strain: Vec::new() };
    Solved::Implicit(StepResult::Static(StaticResult {
        step: step.into(),
        nodes: vec![1, 2, 5],
        displacement: vec![[0.1, -0.2, 0.3], [1.5, 0.0, -2.25], [1e-9, 3.0, -0.0]],
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: Vec::new(),
        von_mises: Vec::new(),
        elements: vec![element(10), element(11)],
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [0.0, 0.0, -10.0],
        reaction_total: [0.0, 0.0, 10.0],
        stats: Stats { dofs: 9, equations: 8, factor_entries: 20, lanczos_vectors: 0 },
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    }))
}

/// A `.fieldcraft` of an empty model holding `results` (step, definition, result), as the engine saves them.
fn file_with(results: &[(&str, [u8; 32], &Solved)]) -> Vec<u8> {
    let refs: Vec<(&str, StoredRef<'_>)> = results.iter().map(|(n, d, r)| (*n, StoredRef { definition: *d, result: r.as_ref() })).collect();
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

fn manifest_of(entries: &[(String, Vec<u8>)]) -> Value {
    let (_, bytes) = entries.iter().find(|(n, _)| n == "fieldcraft.json").unwrap();
    serde_json::from_slice(bytes).unwrap()
}

/// `entries` with the manifest replaced by `edit` applied to it.
fn with_manifest(entries: &[(String, Vec<u8>)], edit: impl FnOnce(&mut Value)) -> Vec<(String, Vec<u8>)> {
    let mut manifest = manifest_of(entries);
    edit(&mut manifest);
    let mut out = entries.to_vec();
    for (name, bytes) in out.iter_mut() {
        if name == "fieldcraft.json" {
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

const DEF: [u8; 32] = [7; 32];

#[test]
fn a_file_packs_the_results_under_results_with_an_aggregate() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    let all = entries(&bytes);
    let names: Vec<&str> = all.iter().map(|(n, _)| n.as_str()).collect();
    assert!(!names.contains(&"results.bin"), "{names:?}");
    let packed = results_entries(&all);
    assert!(packed.len() > 1, "a step is a group of arrays, one entry each");
    let keys: Vec<&String> = packed.iter().map(|(k, _)| k).collect();
    assert!(keys.windows(2).all(|w| w[0] < w[1]), "entries in key order");
    let digest = pack_digest(&packed).unwrap();
    let manifest = manifest_of(&all);
    assert_eq!(manifest["format"], FORMAT);
    assert_eq!(manifest["parts"]["results/"], json!({"bytes": digest.bytes, "sha256": digest.sha256, "entries": digest.entries}));
    assert!(manifest["parts"].get("results.bin").is_none());
    // The entries are stored: no compression between the manifest and the bytes.
    let mut zip = zip::ZipArchive::new(std::io::Cursor::new(&bytes)).unwrap();
    for i in 0..zip.len() {
        let f = zip.by_index_raw(i).unwrap();
        let name = f.name().unwrap().to_string();
        if name.starts_with("results/") {
            assert!(matches!(f.compression(), zip::CompressionMethod::Stored), "{name}");
        }
    }
}

#[test]
fn the_same_results_give_the_same_bytes_and_the_same_results_back() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    assert_eq!(file_with(&[("Static", DEF, &solved)]), bytes);
    let back: ModelFile = read(&bytes).unwrap();
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].definition, DEF);
    assert_eq!(back.results[0].result, solved);
    assert!(back.results_note.is_none());
    let again: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    let extras = Extras { results: again, ..Default::default() };
    assert_eq!(write_with(&back.model, &back.geometry, &[], &back.journal_header, &back.view, &extras).unwrap(), bytes);
}

#[test]
fn a_flipped_byte_in_a_packed_entry_is_invalid_through_the_aggregate() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    let all = entries(&bytes);
    let mut packed = results_entries(&all);
    let last = packed.len() - 1;
    let victim = &mut packed[last].1;
    let at = victim.len() / 2;
    victim[at] ^= 0x01;
    // The ZIP's own checksums are rebuilt by the writer, so only the manifest's aggregate can see the change.
    let mut changed: Vec<(String, Vec<u8>)> = all.iter().filter(|(n, _)| !n.starts_with("results/")).cloned().collect();
    changed.extend(packed.iter().map(|(k, b)| (format!("results/{k}"), b.clone())));
    let manifest = manifest_of(&all);
    let damaged = package(&with_manifest(&changed, |m| *m = manifest.clone()));
    match read(&damaged) {
        Err(Error::Invalid(m)) => assert!(m.contains("results/") && m.contains("damaged"), "{m}"),
        other => panic!("expected the aggregate to refuse the file, got {other:?}"),
    }
}

#[test]
fn an_entry_the_aggregate_does_not_count_is_invalid() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    let mut all = entries(&bytes);
    all.push(("results/zz-extra".into(), b"not counted".to_vec()));
    match read(&package(&all)) {
        Err(Error::Invalid(m)) => assert!(m.contains("results/"), "{m}"),
        other => panic!("expected an invalid file, got {other:?}"),
    }
}

#[test]
fn a_results_entry_in_a_format_six_file_is_invalid() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    let as_six = with_manifest(&entries(&bytes), |m| m["format"] = json!("fieldcraft/6"));
    match read(&package(&as_six)) {
        Err(Error::Invalid(_)) => {}
        other => panic!("expected an invalid file, got {other:?}"),
    }
}

#[test]
fn a_format_seven_or_later_file_listing_results_bin_is_invalid() {
    let solved = static_result("Static");
    let bytes = file_with(&[("Static", DEF, &solved)]);
    let mut all = entries(&bytes);
    all.push(("results.bin".into(), b"MCRSLT14".to_vec()));
    let listed = with_manifest(&all, |m| m["parts"]["results.bin"] = json!({"bytes": 8, "sha256": sha256_hex(b"MCRSLT14")}));
    for format in ["fieldcraft/7", FORMAT] {
        let tagged = with_manifest(&listed, |m| m["format"] = json!(format));
        match read(&package(&tagged)) {
            Err(Error::Invalid(m)) => assert!(m.contains("results.bin"), "{format}: {m}"),
            other => panic!("{format}: expected an invalid file, got {other:?}"),
        }
    }
}

/// Step 7 → 8 changes only the tag: a format 7 file opens with its packed results as they are, and is
/// saved again as the format 8 file of the same model.
#[test]
fn a_format_seven_file_opens_with_its_packed_results() {
    let solved = static_result("Static");
    let current = file_with(&[("Static", DEF, &solved)]);
    let seven = package(&with_manifest(&entries(&current), |m| m["format"] = json!("fieldcraft/7")));
    let (back, format) = fieldcraft_io::read_versioned(&seven).unwrap();
    assert_eq!(format, 7);
    assert_eq!(back, read(&current).unwrap());
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].result, solved);
    let results: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    let extras = Extras { results, ..Default::default() };
    let saved = write_with(&back.model, &back.geometry, &back.journal, &back.journal_header, &back.view, &extras).unwrap();
    assert_eq!(saved, current);
}

#[test]
fn a_step_of_unknown_kind_is_dropped_with_a_note_naming_it() {
    let solved = static_result("Static");
    let other = static_result("Other");
    let bytes = file_with(&[("Static", DEF, &solved), ("Other", [9; 32], &other)]);
    let all = entries(&bytes);
    // The root index of the packed store names `Other`'s kind as one this FieldCraft does not read.
    let mut root: Value = serde_json::from_slice(&results_entries(&all).iter().find(|(k, _)| k == "zarr.json").unwrap().1).unwrap();
    root["attributes"]["fieldcraft"]["steps"]["Other"]["kind"] = json!("fluid.vortex");
    let mut packed = results_entries(&all);
    for (k, b) in packed.iter_mut() {
        if k == "zarr.json" {
            *b = serde_json::to_vec(&root).unwrap();
        }
    }
    let edited = with_results_entries(&all, packed);
    let back = read(&package(&edited)).unwrap();
    let names: Vec<&str> = back.results.iter().map(|s| s.result.step()).collect();
    assert_eq!(names, ["Static"]);
    let note = back.results_note.expect("a note");
    assert!(note.contains("Other") && note.contains("fluid.vortex"), "{note}");
}

#[test]
fn a_format_six_file_with_results_bin_still_reads_its_results() {
    let solved = static_result("Static");
    let fluid = [("Static", DEF, solved.as_ref())];
    let refs: Vec<(&str, StoredRef<'_>)> = fluid.iter().map(|(n, d, r)| (*n, StoredRef { definition: *d, result: *r })).collect();
    let legacy = common::legacy::encode(&refs).unwrap();
    let base = file_with(&[]);
    let mut all: Vec<(String, Vec<u8>)> = entries(&base);
    all.push(("results.bin".into(), legacy.clone()));
    let six = with_manifest(&all, |m| {
        m["format"] = json!("fieldcraft/6");
        m["parts"]["results.bin"] = json!({"bytes": legacy.len(), "sha256": sha256_hex(&legacy)});
    });
    let back = read(&package(&six)).unwrap();
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].result, solved);
}

/// An explicit-dynamics result of a step the model solves by the implicit dynamic procedure is recorded as
/// `implicit_dynamic`; without such a step it is `explicit`. Either reads back as the same result.
#[test]
fn implicit_dynamic_results_are_named_from_the_model() {
    use fieldcraft_explicit::{Energies, ExplicitResult, History};
    use fieldcraft_model::steps::ImplicitDynamic;
    use fieldcraft_model::{Procedure, Step};
    let result = ExplicitResult {
        step: "Shake".into(),
        nodes: vec![1],
        elements: Vec::new(),
        frames: Vec::new(),
        history: History::default(),
        controlling: Vec::new(),
        initial_increment: 0.0,
        increments: 0,
        time: 0.0,
        completed: false,
        total_mass: 0.0,
        energy: Energies::default(),
        initial_kinetic: 0.0,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        warnings: Vec::new(),
    };
    let solved = Solved::Explicit(result);
    let kind_written = |model: &Model| -> String {
        let extras = Extras { results: vec![("Shake", StoredRef { definition: DEF, result: solved.as_ref() })], ..Default::default() };
        let bytes = write_with(model, &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &extras).unwrap();
        let back = read(&bytes).unwrap();
        assert_eq!(back.results[0].result, solved);
        let root = entries(&bytes).into_iter().find(|(n, _)| n == "results/zarr.json").unwrap().1;
        let root: Value = serde_json::from_slice(&root).unwrap();
        root["attributes"]["fieldcraft"]["steps"]["Shake"]["kind"].as_str().unwrap().to_string()
    };
    assert_eq!(kind_written(&Model::default()), "explicit");
    let mut model = Model::default();
    model.add_step(Step::new("Shake", Procedure::ImplicitDynamic(ImplicitDynamic::new(1e-3, 1e-5))), None).unwrap();
    assert_eq!(kind_written(&model), "implicit_dynamic");
}
