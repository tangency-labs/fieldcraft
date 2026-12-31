//! Format-8 persistence tests for steady and transient `CoupledTemperatureDisplacement` steps:
//! - Steady coupled steps (`transient: None`) serialize `model.json`, packed `results/` (`SCHEMA = 1`),
//!   and legacy `results.bin` byte-for-byte identically to the pre-change layout.
//! - Transient coupled steps (`transient: Some(_)`) persist under format 8 (`fieldcraft/8`, NO
//!   `FORMAT_VERSION` bump) with static `SCHEMA = 2`, preserving every frame, time, displacement,
//!   temperature, sparse reaction, reference point, and stress bit-for-bit.

mod common;

use std::io::{Read, Write};

use fieldcraft_fem::element::PointStress;
use fieldcraft_io::results::{Solved, StoredRef};
use fieldcraft_io::rstore::kinds::static_;
use fieldcraft_io::rstore::step_id;
use fieldcraft_io::store::pack_digest;
use fieldcraft_io::{Error, Extras, FORMAT, FORMAT_VERSION, Geometry, JournalHeader, View, read, sha256_hex, write_with};
use fieldcraft_model::{
    BoundaryCondition, Directional, Elastic, ElementKind, Formulation, Load, Material, Model, Procedure, Section, SectionKind, Set, Step, Target,
    Thermal, Transient,
};
use fieldcraft_solver::StepResult;
use fieldcraft_solver::analysis::{ElementStress, PointResult, StaticResult, Stats};
use fieldcraft_solver::coupled::{TransientCoupledFrame, TransientCoupledHistory};
use fieldcraft_solver::nonlinear::PointFrame;
use serde_json::{Value, json};

const DEF_STEADY: [u8; 32] = [0x11; 32];
const DEF_TRANSIENT: [u8; 32] = [0x22; 32];

fn zip_entries(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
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

fn repack_zip(entries: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut zip = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
    for (name, bytes) in entries {
        let options = zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored);
        zip.start_file(name.as_str(), options).unwrap();
        zip.write_all(bytes).unwrap();
    }
    zip.finish().unwrap().into_inner()
}

fn coupled_model(step_name: &str, procedure: Procedure) -> Model {
    let mut m = Model::default();
    let xyz =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
    for (i, p) in xyz.into_iter().enumerate() {
        m.set_node(i as u32 + 1, p).unwrap();
    }
    m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material {
            elastic: Some(Elastic::Isotropic { young: 200e9, poisson: 0.3 }),
            density: Some(7800.0),
            thermal: Some(Thermal {
                conductivity: Some(Directional::Isotropic(45.0)),
                specific_heat: Some(460.0),
                expansion: Some(Directional::Isotropic(1.2e-5)),
                reference_temperature: 293.15,
            }),
            ..Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_boundary_condition("cold", BoundaryCondition::Temperature { target: Target::Set("base".into()), value: 293.15 }).unwrap();
    m.add_load("src", Load::HeatSource { set: "all".into(), power: 1.0e5 }).unwrap();
    let mut step = Step::new(step_name, procedure);
    step.boundary_conditions.insert("fix".into());
    step.boundary_conditions.insert("cold".into());
    step.loads.insert("src".into());
    m.add_step(step, None).unwrap();
    m
}

fn steady_coupled_result(step: &str) -> StaticResult {
    let pt = PointStress { xyz: [0.5, 0.5, 0.5], strain: [1e-4, 2e-4, -1e-4, 0.0, 0.0, 0.0], stress: [20e6, 40e6, -10e6, 1e6, -2e6, 3e6] };
    StaticResult {
        step: step.into(),
        nodes: vec![1, 2, 5],
        displacement: vec![[0.0, -0.0, 0.0], [1.25e-4, -2.5e-5, 3.0e-5], [2.5e-4, 1.0e-5, -1.5e-5]],
        rotation: vec![[0.0; 3]; 3],
        reaction: vec![[-120.0, 0.0, 35.5], [0.0; 3], [120.0, 0.0, -35.5]],
        reaction_moment: vec![[0.0; 3]; 3],
        stress: vec![[10e6, 20e6, 30e6, -1e6, 2e6, -3e6], [5e6; 6], [-2.5e6; 6]],
        von_mises: vec![18.0e6, 9.0e6, 4.5e6],
        elements: vec![ElementStress {
            label: 1,
            kind: ElementKind::Hex8,
            points: vec![pt],
            nodal: vec![[10e6, 20e6, 30e6, -1e6, 2e6, -3e6]],
            plastic_strain: Vec::new(),
        }],
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [0.0; 3],
        reaction_total: [0.0; 3],
        stats: Stats { dofs: 9, equations: 6, factor_entries: 18, lanczos_vectors: 0 },
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: Some(vec![293.15, 310.25, 335.5]),
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
        transient_coupled: None,
    }
}

fn transient_coupled_result(step: &str, with_stress: bool) -> StaticResult {
    let mut base = steady_coupled_result(step);
    base.reference_points =
        vec![PointResult { name: "rp_y".into(), label: 100, displacement: [0.0, 2.5e-4, 0.0, 0.0, 0.0, 0.0], reaction: [0.0; 6] }];
    let frame0 = TransientCoupledFrame {
        time: 0.0,
        displacement: vec![[0.0, -0.0, 0.0], [0.0, 0.0, -0.0], [0.0, 0.0, 0.0]],
        reaction: Vec::new(),
        reference_points: vec![PointFrame { displacement: [0.0; 6], reaction: [0.0; 6] }],
        temperature: vec![373.15, 373.15, 373.15],
        stress: if with_stress { vec![[0.0; 6]; 3] } else { Vec::new() },
    };
    let frame1 = TransientCoupledFrame {
        time: 1.5,
        displacement: vec![[0.0, 0.0, 0.0], [0.75e-4, -1.25e-5, 1.5e-5], [1.5e-4, 0.5e-5, -0.75e-5]],
        reaction: vec![(0, [-80.0, 0.0, 20.0]), (2, [80.0, 0.0, -20.0])],
        reference_points: vec![PointFrame { displacement: [0.0, 1.25e-4, 0.0, 0.0, 0.0, 0.0], reaction: [0.0; 6] }],
        temperature: vec![365.25, 340.0, 302.5],
        stress: if with_stress {
            vec![[0.0, -72.5e6, -72.5e6, 0.0, 0.0, 0.0], [0.0, -15.0e6, -15.0e6, 0.0, 0.0, 0.0], [0.0, 108.25e6, 108.25e6, 0.0, 0.0, 0.0]]
        } else {
            Vec::new()
        },
    };
    let frame2 = TransientCoupledFrame {
        time: 10.0,
        displacement: base.displacement.clone(),
        reaction: vec![(0, [-120.0, 0.0, 35.5]), (2, [120.0, 0.0, -35.5])],
        reference_points: vec![PointFrame { displacement: [0.0, 2.5e-4, 0.0, 0.0, 0.0, 0.0], reaction: [0.0; 6] }],
        temperature: base.temperature.clone().unwrap(),
        stress: if with_stress { base.stress.clone() } else { Vec::new() },
    };
    base.transient_coupled = Some(TransientCoupledHistory { frames: vec![frame0, frame1, frame2] });
    base
}

/// Saving a model + steady `CoupledTemperatureDisplacement` (without `transient`) produces
/// byte-for-byte identical `model.json`, format-8 `results/` (`SCHEMA = 1`, zero transient keys
/// or arrays), and format-6 `results.bin` compared to the pre-change layout.
#[test]
fn steady_coupled_format8_is_byte_for_byte_identical_to_pre_change_layout() {
    assert_eq!(FORMAT_VERSION, 8, "format version must remain 8");
    assert_eq!(FORMAT, "fieldcraft/8");
    assert_eq!(static_::BASE_SCHEMA, 1);

    let model = coupled_model("Coupled", Procedure::CoupledTemperatureDisplacement { transient: None, output_interval: None });
    let result = steady_coupled_result("Coupled");
    let solved = Solved::Implicit(StepResult::Static(result.clone()));
    let extras = Extras { results: vec![("Coupled", StoredRef { definition: DEF_STEADY, result: solved.as_ref() })], ..Default::default() };
    let bytes = write_with(&model, &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &extras).unwrap();
    let entries = zip_entries(&bytes);

    // 1. model.json matches the exact pre-change steady coupled serialization (no transient/output_interval keys).
    let model_bytes = &entries.iter().find(|(n, _)| n == "model.json").unwrap().1;
    let model_text = std::str::from_utf8(model_bytes).unwrap();
    assert!(!model_text.contains("\"transient\""), "steady model.json must omit transient: {model_text}");
    assert!(!model_text.contains("\"output_interval\""), "steady model.json must omit output_interval: {model_text}");
    let model_json: Value = serde_json::from_slice(model_bytes).unwrap();
    assert_eq!(model_json["steps"][0]["procedure"], json!({"type": "coupled_temperature_displacement"}));
    // Re-parsing a legacy pre-change model.json + full archive produces the exact same Model and identical bytes.
    let parsed_model: Model = serde_json::from_slice(model_bytes).unwrap();
    assert_eq!(parsed_model, model.without_mesh());
    let mut reserialized = serde_json::to_vec_pretty(&parsed_model).unwrap();
    reserialized.push(b'\n');
    assert_eq!(reserialized, model_bytes.as_slice());
    let read_back = read(&bytes).unwrap();
    assert_eq!(read_back.model, model);

    // 2. results/zarr.json records static SCHEMA = 1 and the step head matches the pre-change Head layout byte-for-byte.
    let root_bytes = &entries.iter().find(|(n, _)| n == "results/zarr.json").unwrap().1;
    let root_json: Value = serde_json::from_slice(root_bytes).unwrap();
    let entry = &root_json["attributes"]["fieldcraft"]["steps"]["Coupled"];
    assert_eq!(entry["kind"], json!("static"));
    assert_eq!(entry["schema"], json!(1));
    assert!(entries.iter().all(|(n, _)| !n.contains("transient_frames")), "steady coupled step must write zero transient_frames entries");

    let step_zarr = format!("results/{}/zarr.json", step_id("Coupled"));
    let step_bytes = &entries.iter().find(|(n, _)| n == &step_zarr).unwrap().1;
    let step_json: Value = serde_json::from_slice(step_bytes).unwrap();
    let actual_head = &step_json["attributes"]["fieldcraft"]["head"];
    assert!(actual_head.get("transient_coupled").is_none(), "steady head must omit transient_coupled: {actual_head}");
    let expected_pre_change_head = json!({
        "step": "Coupled",
        "stats": {"dofs": 9, "equations": 6, "factor_entries": 18, "lanczos_vectors": 0},
        "temperature": true,
        "reaction": true,
        "reaction_moment": true,
        "nonlinear": false,
        "iterations": 0,
        "end_state_temperatures": false
    });
    assert_eq!(serde_json::to_vec(actual_head).unwrap(), serde_json::to_vec(&expected_pre_change_head).unwrap());

    // 3. Legacy format-6 results.bin encodes/decodes identically with transient_coupled == None.
    let legacy_refs = vec![("Coupled", StoredRef { definition: DEF_STEADY, result: solved.as_ref() })];
    let legacy_bin = common::legacy::encode(&legacy_refs).unwrap();
    let legacy_bin_2 = common::legacy::encode(&legacy_refs).unwrap();
    assert_eq!(legacy_bin, legacy_bin_2, "legacy results.bin bytes must be deterministic and identical");
    let base_zip = write_with(&model, &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &Extras::default()).unwrap();
    let mut six_entries = common::as_format(&zip_entries(&base_zip), 6);
    six_entries.push(("results.bin".into(), legacy_bin.clone()));
    for (name, data) in &mut six_entries {
        if name == "fieldcraft.json" {
            let mut m: Value = serde_json::from_slice(data).unwrap();
            m["parts"]["results.bin"] = json!({"bytes": legacy_bin.len(), "sha256": sha256_hex(&legacy_bin)});
            *data = serde_json::to_vec_pretty(&m).unwrap();
        }
    }
    let legacy_back = read(&repack_zip(&six_entries)).unwrap();
    assert_eq!(legacy_back.results.len(), 1);
    assert_eq!(legacy_back.results[0].result, solved);

    // 4. Full format-8 read + re-save produces byte-for-byte identical archive.
    let back = read(&bytes).unwrap();
    assert!(back.results_note.is_none(), "{:?}", back.results_note);
    assert_eq!(back.model, model);
    assert_eq!(back.results[0].result, solved);
    let again_refs: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    let resaved =
        write_with(&back.model, &back.geometry, &[], &back.journal_header, &back.view, &Extras { results: again_refs, ..Default::default() })
            .unwrap();
    assert_eq!(resaved, bytes);
}

/// Saving and reopening a transient coupled step persists under format 8 (`SCHEMA = 2`, no
/// `FORMAT_VERSION` bump) and preserves every frame, time, displacement, temperature, reaction,
/// reference point, and stress bit-for-bit.
#[test]
fn transient_coupled_format8_round_trips_bit_for_bit_with_schema_2() {
    assert_eq!(FORMAT_VERSION, 8);
    assert_eq!(static_::SCHEMA, 2);

    let tr = Transient { end_time: 10.0, increment: 0.5, theta: 0.5, initial_temperature: 373.15 };
    let model = coupled_model("Shock", Procedure::CoupledTemperatureDisplacement { transient: Some(tr), output_interval: Some(1.5) });
    let result = transient_coupled_result("Shock", true);
    let solved = Solved::Implicit(StepResult::Static(result.clone()));

    // Verify kind-level bit-exact round-trip (every array read, zero unread arrays).
    common::assert_bit_exact(solved.as_ref());

    // Full .fieldcraft format-8 round-trip.
    let extras = Extras { results: vec![("Shock", StoredRef { definition: DEF_TRANSIENT, result: solved.as_ref() })], ..Default::default() };
    let bytes = write_with(&model, &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &extras).unwrap();
    let entries = zip_entries(&bytes);

    let manifest: Value = serde_json::from_slice(&entries.iter().find(|(n, _)| n == "fieldcraft.json").unwrap().1).unwrap();
    assert_eq!(manifest["format"], FORMAT);

    let root: Value = serde_json::from_slice(&entries.iter().find(|(n, _)| n == "results/zarr.json").unwrap().1).unwrap();
    assert_eq!(root["attributes"]["fieldcraft"]["steps"]["Shock"]["kind"], json!("static"));
    assert_eq!(root["attributes"]["fieldcraft"]["steps"]["Shock"]["schema"], json!(2));

    let back = read(&bytes).unwrap();
    assert!(back.results_note.is_none(), "unread arrays or drop note: {:?}", back.results_note);
    assert_eq!(back.model, model);
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].definition, DEF_TRANSIENT);
    assert_eq!(back.results[0].result, solved);
    assert_eq!(common::bits(back.results[0].result.as_ref()), common::bits(solved.as_ref()));

    let Solved::Implicit(StepResult::Static(back_static)) = &back.results[0].result else { panic!("expected static") };
    assert_eq!(format!("{back_static:?}"), format!("{result:?}"));
    let orig_frames = &result.transient_coupled.as_ref().unwrap().frames;
    let back_frames = &back_static.transient_coupled.as_ref().unwrap().frames;
    assert_eq!(back_frames.len(), orig_frames.len());
    for (a, b) in orig_frames.iter().zip(back_frames) {
        assert_eq!(a.time.to_bits(), b.time.to_bits());
        assert_eq!(a.temperature.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), b.temperature.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
        assert_eq!(
            a.displacement.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>(),
            b.displacement.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(
            a.stress.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>(),
            b.stress.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(a.reaction.len(), b.reaction.len());
        for ((ia, ra), (ib, rb)) in a.reaction.iter().zip(&b.reaction) {
            assert_eq!(ia, ib);
            assert_eq!(ra.map(f64::to_bits), rb.map(f64::to_bits));
        }
        assert_eq!(a.reference_points.len(), b.reference_points.len());
        for (pa, pb) in a.reference_points.iter().zip(&b.reference_points) {
            assert_eq!(pa.displacement.map(f64::to_bits), pb.displacement.map(f64::to_bits));
            assert_eq!(pa.reaction.map(f64::to_bits), pb.reaction.map(f64::to_bits));
        }
    }

    // Re-saving produces identical bytes.
    let again_refs: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    let resaved =
        write_with(&back.model, &back.geometry, &[], &back.journal_header, &back.view, &Extras { results: again_refs, ..Default::default() })
            .unwrap();
    assert_eq!(resaved, bytes);
}

#[test]
fn transient_coupled_without_frame_stress_round_trips_bit_for_bit() {
    let result = transient_coupled_result("ShockNoStress", false);
    let solved = Solved::Implicit(StepResult::Static(result));
    common::assert_bit_exact(solved.as_ref());
}

/// In an archive with both a schema-1 steady step and a newer-schema step, only the newer step is
/// dropped with a version note while the model and the schema-1 step open intact.
#[test]
fn newer_static_schema_is_isolated_to_that_step() {
    let steady = Solved::Implicit(StepResult::Static(steady_coupled_result("Steady")));
    let transient = Solved::Implicit(StepResult::Static(transient_coupled_result("Shock", true)));
    let extras = Extras {
        results: vec![
            ("Steady", StoredRef { definition: DEF_STEADY, result: steady.as_ref() }),
            ("Shock", StoredRef { definition: DEF_TRANSIENT, result: transient.as_ref() }),
        ],
        ..Default::default()
    };
    let bytes = write_with(&Model::default(), &Geometry::default(), &[], &JournalHeader::default(), &View::default(), &extras).unwrap();
    let mut all = zip_entries(&bytes);
    let mut packed: Vec<(String, Vec<u8>)> = all.iter().filter_map(|(n, b)| n.strip_prefix("results/").map(|k| (k.to_string(), b.clone()))).collect();
    for (k, b) in &mut packed {
        if k == "zarr.json" {
            let mut root: Value = serde_json::from_slice(b).unwrap();
            assert_eq!(root["attributes"]["fieldcraft"]["steps"]["Steady"]["schema"], json!(1));
            assert_eq!(root["attributes"]["fieldcraft"]["steps"]["Shock"]["schema"], json!(2));
            root["attributes"]["fieldcraft"]["steps"]["Shock"]["schema"] = json!(static_::SCHEMA + 1);
            *b = serde_json::to_vec(&root).unwrap();
        }
    }
    let digest = pack_digest(&packed).unwrap();
    all.retain(|(n, _)| !n.starts_with("results/"));
    all.extend(packed.into_iter().map(|(k, b)| (format!("results/{k}"), b)));
    for (name, data) in &mut all {
        if name == "fieldcraft.json" {
            let mut m: Value = serde_json::from_slice(data).unwrap();
            m["parts"]["results/"] = json!({"bytes": digest.bytes, "sha256": digest.sha256, "entries": digest.entries});
            *data = serde_json::to_vec_pretty(&m).unwrap();
        }
    }
    let back = read(&repack_zip(&all)).unwrap();
    let kept: Vec<&str> = back.results.iter().map(|s| s.result.step()).collect();
    assert_eq!(kept, ["Steady"]);
    let note = back.results_note.expect("version drop note");
    assert!(note.contains("Shock") && note.contains("schema"), "{note}");
}

#[test]
fn malformed_transient_coupled_histories_are_refused() {
    let bad = |mutate: fn(&mut StaticResult), needle: &str| {
        let mut r = transient_coupled_result("Bad", true);
        mutate(&mut r);
        match static_::check(&r) {
            Err(Error::Invalid(m)) => assert!(m.contains(needle), "expected `{needle}` in `{m}`"),
            other => panic!("expected Invalid({needle}), got {other:?}"),
        }
    };
    bad(|r| r.transient_coupled.as_mut().unwrap().frames.clear(), "no frames");
    bad(|r| r.transient_coupled.as_mut().unwrap().frames[1].time = 0.0, "strictly increasing");
    bad(|r| r.transient_coupled.as_mut().unwrap().frames[0].time = f64::NAN, "finite");
    bad(
        |r| {
            r.transient_coupled.as_mut().unwrap().frames[0].displacement.pop();
        },
        "displacement",
    );
    bad(
        |r| {
            r.transient_coupled.as_mut().unwrap().frames[0].temperature.pop();
        },
        "temperature",
    );
    bad(
        |r| {
            r.transient_coupled.as_mut().unwrap().frames[1].stress.pop();
        },
        "stress",
    );
    bad(|r| r.transient_coupled.as_mut().unwrap().frames[0].reference_points.clear(), "reference points");
    bad(|r| r.transient_coupled.as_mut().unwrap().frames[1].reaction = vec![(2, [1.0; 3]), (0, [1.0; 3])], "ascending");
    bad(|r| r.transient_coupled.as_mut().unwrap().frames[1].reaction = vec![(99, [1.0; 3])], "ascending");
    bad(|r| r.nonlinear = Some(Default::default()), "both nonlinear and transient coupled");
}
