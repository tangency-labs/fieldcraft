//! The legacy `results.bin` decoder: the encodings that must keep opening open as they did, a stored result is
//! checked by its kind's check before it is used or written, and the test-only writer's bytes read back.

mod common;

use std::path::{Path, PathBuf};

use common::legacy::{encode, part};
use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, Reference, StopReason};
use fieldcraft_io::results::legacy::{Decoded, MAGIC, READ_AS_IS, decode, is_newer};
use fieldcraft_io::results::{Solved, SolvedRef, Stored, StoredRef};
use fieldcraft_io::rstore::kinds::check_solved;
use fieldcraft_io::{Extras, Geometry, JournalHeader, View, read, write_with};
use fieldcraft_model::Model;

/// A finite-volume result of three cells, two frames, one force group and one probe.
fn fv_result() -> FvResult {
    FvResult {
        step: "Flow".into(),
        cells: vec![3, 7, 9],
        nodes: vec![1, 2, 4, 5, 8],
        frames: vec![
            FvFrame { time: 0.0, velocity: vec![[0.0; 3]; 3], pressure: vec![0.0; 3], vorticity: vec![0.0; 3] },
            FvFrame {
                time: 0.5,
                velocity: vec![[1.0, -0.0, 2.5], [0.25, 0.5, 0.0], [-1.0, 0.0, 0.0]],
                pressure: vec![1.5, -2.0, 0.0],
                vorticity: vec![0.5, -0.25, 3.0],
            },
        ],
        history: FvHistory {
            times: vec![0.0, 0.5],
            groups: vec![ForceGroup {
                name: "Wall".into(),
                about: [0.0, 0.0, 0.0],
                forces: vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
                moments: vec![[0.0; 3]; 2],
            }],
            probes: vec![ProbeHistory { at: [1.0, 2.0, 3.0], cell: Some(7), velocity: vec![[0.0; 3]; 2], pressure: vec![0.0, 1.0] }],
        },
        reference: Some(Reference { density: 1.2, speed: 10.0, length: 1.0, depth: 1.0, drag: [1.0, 0.0, 0.0], lift: [0.0, 0.0, 1.0] }),
        stats: FvStats { cells: 3, steps: 2, dt: 1e-3, sound_speed: 340.0, mach: 0.03, line_bound: 1.0, sweeps: 4, backend: "cpu".into() },
        monitors: vec![MonitorSeries { id: "drag".into(), times: vec![0.0, 0.5], values: vec![1.0, 2.0] }],
        warnings: vec!["a note".into()],
        stop: StopReason::Completed {},
        normal: None,
        wall_cells: Vec::new(),
    }
}

/// The directory of the committed fixtures of results encoding `encoding` (the engine's test folder).
fn fixtures(encoding: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../engine/tests/results").join(encoding)
}

/// Every model fixture of `encoding`, by file name in name order.
fn fixture_files(encoding: &str) -> Vec<(String, Vec<u8>)> {
    let mut names: Vec<String> = std::fs::read_dir(fixtures(encoding))
        .unwrap_or_else(|e| panic!("{encoding}: {e}"))
        .filter_map(|entry| entry.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
        .filter(|name| fieldcraft_io::is_model_path(Path::new(name)))
        .collect();
    names.sort();
    names
        .into_iter()
        .map(|name| {
            let bytes = std::fs::read(fixtures(encoding).join(&name)).unwrap_or_else(|e| panic!("{encoding}/{name}: {e}"));
            (name, bytes)
        })
        .collect()
}

/// The encoding this version reads for its results is MCRSLT16, and MCRSLT14 and MCRSLT15 are read as they are.
#[test]
fn the_current_encoding_is_mcrslt16_and_mcrslt14_and_15_read_as_they_are() {
    assert_eq!(MAGIC, b"MCRSLT16");
    assert_eq!(READ_AS_IS, &[b"MCRSLT14", b"MCRSLT15"]);
}

/// Every fixture of the current encoding opens with its results, each of them checked.
#[test]
fn every_fixture_of_the_current_encoding_opens_with_its_results() {
    for (name, bytes) in fixture_files("MCRSLT16") {
        let file = read(&bytes).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(file.results_note.is_none(), "{name}: {:?}", file.results_note);
        assert!(!file.results.is_empty(), "{name}: its results open");
        for stored in &file.results {
            assert!(check_solved(stored.result.as_ref()).is_ok(), "{name}: `{}` passes its check", stored.result.step());
        }
    }
}

/// The fixtures of MCRSLT14 and MCRSLT15 open with their results as they are: each later encoding only adds a kind.
#[test]
fn the_fixtures_of_mcrslt14_and_15_open_with_their_results() {
    for encoding in ["MCRSLT14", "MCRSLT15"] {
        for (name, bytes) in fixture_files(encoding) {
            let file = read(&bytes).unwrap_or_else(|e| panic!("{encoding}/{name}: {e}"));
            assert!(file.results_note.is_none(), "{encoding}/{name}: {:?}", file.results_note);
            assert!(!file.results.is_empty(), "{encoding}/{name}: its results open");
        }
    }
}

/// Every fixture of MCRSLT14, 15 and 16 saves as format 7 with its results (the save checks each with its kind's
/// check and refuses one that fails) and reopens with the same results, bit for bit.
#[test]
fn every_legacy_fixture_saves_as_format_7_with_its_results() {
    for encoding in ["MCRSLT14", "MCRSLT15", "MCRSLT16"] {
        for (name, bytes) in fixture_files(encoding) {
            let file = read(&bytes).unwrap_or_else(|e| panic!("{encoding}/{name}: {e}"));
            let extras = Extras {
                mesh_replacements: file.mesh_replacements.clone(),
                results: file.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect(),
                external: file.external.as_ref(),
                external_view: file.external_view.clone(),
                embed: file.embedded.iter().map(|(k, v)| (k.clone(), v.as_slice())).collect(),
                run: file.run.clone(),
            };
            let saved = write_with(&file.model, &file.geometry, &file.journal, &file.journal_header, &file.view, &extras)
                .unwrap_or_else(|e| panic!("{encoding}/{name}: saved as format 7: {e}"));
            let back = read(&saved).unwrap_or_else(|e| panic!("{encoding}/{name}: reopened: {e}"));
            assert!(back.results_note.is_none(), "{encoding}/{name}: {:?}", back.results_note);
            let bits = |results: &[Stored]| -> Vec<(String, [u8; 32], Vec<u8>)> {
                results.iter().map(|s| (s.result.step().to_string(), s.definition, common::bits(s.result.as_ref()))).collect()
            };
            assert_eq!(bits(&back.results), bits(&file.results), "{encoding}/{name}: the results reopen as they were");
        }
    }
}

/// An encoding before MCRSLT14 is reported as another encoding, so its results are not read; a later one is newer.
#[test]
fn encodings_before_mcrslt14_are_other_versions() {
    for n in 1..=13 {
        let magic = format!("MCRSLT{n:02}");
        assert_eq!(decode(magic.as_bytes()).unwrap(), Decoded::OtherVersion(magic.clone()), "{magic}");
        assert!(!is_newer(&magic), "{magic} is older");
    }
    assert!(is_newer("MCRSLT17"));
}

/// A finite-volume result is written and read back equal, and its bytes are the same when written again.
#[test]
fn a_result_round_trips_through_the_encoding() {
    let want = fv_result();
    let bytes = encode(&[("Flow", StoredRef { definition: [3; 32], result: SolvedRef::FluidFv(&want) })]).unwrap();
    let want_stored = vec![Stored { definition: [3; 32], result: Solved::FluidFv(Box::new(want)) }];
    assert_eq!(decode(&bytes).unwrap(), Decoded::Results(want_stored.clone()));
    let again = encode(&[("Flow", StoredRef { definition: [3; 32], result: want_stored[0].result.as_ref() })]).unwrap();
    assert_eq!(again, bytes);
}

/// A result that fails its check is refused by the reader, and by saving a model with it.
#[test]
fn a_result_that_fails_its_check_is_refused_on_save_and_on_read() {
    let mut short = fv_result();
    short.frames[1].pressure.pop();
    let short_ref = SolvedRef::FluidFv(&short);
    assert!(check_solved(short_ref).is_err(), "two pressures for three cells");

    let saved = write_with(
        &Model::default(),
        &Geometry::default(),
        &[],
        &JournalHeader::default(),
        &View::default(),
        &Extras { results: vec![("Flow", StoredRef { definition: [3; 32], result: short_ref })], ..Default::default() },
    );
    assert!(saved.is_err(), "a model with a result that would not open is not saved");

    let payload = fieldcraft_io::codec::encode(&short).unwrap();
    let e = decode(&part("Flow", 8, &payload)).unwrap_err().to_string();
    assert!(e.contains("`Flow`") && e.contains("pressure"), "{e}");
}
