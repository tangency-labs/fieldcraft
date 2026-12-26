//! `.fieldcraft` files: round trips, stable bytes and hostile files.

mod common;

use std::io::{Cursor, Read, Write};

use fieldcraft_io::{Error, Geometry, Item, ItemKind, ModelFile, SourceFile, View, mesh, read, write};
use fieldcraft_model::{DisplaySystem, ElementKind, Entity, GeometryRef, Model, Procedure, Step};
use serde_json::{Value, json};

/// A hex and a tet sharing a face, tagged on geometry, with a few definitions.
fn sample() -> ModelFile {
    let mut m = Model::default();
    let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.], [0.5, 0.5, -1.0]];
    for (i, c) in corners.into_iter().enumerate() {
        m.set_node(i as u32 + 1, c).unwrap();
    }
    m.set_node(42, [-0.0, 1e-300, 123456.789]).unwrap();
    m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
    m.set_element(7, ElementKind::Tet4, vec![1, 3, 2, 9]).unwrap();
    let body = m.geometry_tag(&GeometryRef::body("Body1").unwrap()).unwrap();
    let top = m.geometry_tag(&GeometryRef::face("Body1", "F2:top").unwrap()).unwrap();
    let edge = m.geometry_tag(&GeometryRef::new("Body1", Entity::Edge("E1".into())).unwrap()).unwrap();
    let vertex = m.geometry_tag(&GeometryRef::new("Body1", Entity::Vertex("V1".into())).unwrap()).unwrap();
    m.tag_element(1, body).unwrap();
    m.tag_element_face(1, 2, top).unwrap();
    m.tag_element_edge(1, 1, edge).unwrap();
    m.tag_element(7, body).unwrap();
    m.tag_node(1, vertex).unwrap();
    m.set_display_units(DisplaySystem::from_label("mm-t-s-N-MPa"));
    let set = serde_json::from_value(json!({"geometry": [{"body": "Body1"}]})).unwrap();
    m.add_set("all", set).unwrap();
    let steel = serde_json::from_value(json!({"elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}, "density": 7.85e-9})).unwrap();
    m.add_material("Steel", steel).unwrap();
    let geometry = Geometry {
        design: Some(SourceFile::of("parts/plate.solidcraft", b"design bytes").unwrap()),
        meshes: vec![SourceFile::of("/abs/tet.3mf", b"3mf bytes").unwrap()],
    };
    let journal =
        vec![("mesh.node.add".to_string(), json!({"label": 1, "xyz": [0, 0, 0]})), ("model.units".to_string(), json!({"system": "mm-t-s-N-MPa"}))];
    let view = View {
        hidden: [Item { kind: ItemKind::Datum, name: "Sym".into() }, Item { kind: ItemKind::Body, name: "Body1".into() }].into(),
        ..View::default()
    };
    ModelFile { model: m, geometry, journal, journal_header: Default::default(), view, ..ModelFile::default() }
}

fn bytes_of(f: &ModelFile) -> Vec<u8> {
    write(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view).unwrap()
}

/// The package's parts, by name.
fn parts(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
    let mut zip = zip::ZipArchive::new(Cursor::new(bytes)).unwrap();
    (0..zip.len())
        .map(|i| {
            let mut f = zip.by_index(i).unwrap();
            let mut b = Vec::new();
            f.read_to_end(&mut b).unwrap();
            (f.name().unwrap().to_string(), b)
        })
        .collect()
}

/// A package of these parts, written as given (no checksums fixed up).
fn package(parts: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut zip = zip::ZipWriter::new(Cursor::new(Vec::new()));
    for (name, bytes) in parts {
        zip.start_file(name, zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored)).unwrap();
        zip.write_all(bytes).unwrap();
    }
    zip.finish().unwrap().into_inner()
}

/// Replace one part and fix the manifest's size and hash for it, so the change reaches the
/// part's own checks.
fn with_part(bytes: &[u8], name: &str, new: Vec<u8>) -> Vec<u8> {
    let mut ps = parts(bytes);
    let mut manifest: Value = serde_json::from_slice(&ps[0].1).unwrap();
    manifest["parts"][name] = json!({"bytes": new.len(), "sha256": fieldcraft_io::sha256_hex(&new)});
    ps[0].1 = serde_json::to_vec(&manifest).unwrap();
    for p in &mut ps {
        if p.0 == name {
            p.1 = new.clone();
        }
    }
    package(&ps)
}

fn with_manifest(bytes: &[u8], edit: impl FnOnce(&mut Value)) -> Vec<u8> {
    let mut ps = parts(bytes);
    let mut manifest: Value = serde_json::from_slice(&ps[0].1).unwrap();
    edit(&mut manifest);
    ps[0].1 = serde_json::to_vec(&manifest).unwrap();
    package(&ps)
}

/// Fatigue data (#1033) came with format 8: a file that holds it is never tagged with format 7, whose released
/// reader refuses the fields, and a model without it writes neither.
#[test]
fn fatigue_data_is_written_as_format_eight() {
    let mut f = sample();
    f.model.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
    let model_json = |bytes: &[u8]| -> Value { serde_json::from_slice(&parts(bytes)[1].1).unwrap() };
    let without = model_json(&bytes_of(&f));
    assert!(without.get("fatigue").is_none() && without["materials"]["Steel"].get("fatigue").is_none());

    let data = json!({"curve": {"type": "basquin", "coefficient": 1.0e9, "exponent": -0.1}, "endurance_limit": 2.0e8});
    let steel = json!({"elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}, "fatigue": data});
    f.model.add_material("Fatigued", serde_json::from_value(steel).unwrap()).unwrap();
    let loading = json!({"type": "stress_ratio", "ratio": -1.0});
    let assessment = json!({"loading": loading, "measure": "signed_von_mises", "mean_stress": "none"});
    f.model.set_fatigue("Load", serde_json::from_value(assessment).unwrap()).unwrap();
    let bytes = bytes_of(&f);
    let manifest: Value = serde_json::from_slice(&parts(&bytes)[0].1).unwrap();
    assert_eq!(manifest["format"], fieldcraft_io::FORMAT);
    assert!(fieldcraft_io::format_of(Cursor::new(&bytes)).unwrap() >= 8);
    let written = model_json(&bytes);
    assert_eq!(written["materials"]["Fatigued"]["fatigue"], data);
    assert_eq!(written["fatigue"]["Load"]["loading"], loading);
    assert_eq!(read(&bytes).unwrap(), f);
}

/// A format 4 archive retains its model and geometry units on migration. The reader checks
/// external parts and display settings against the version declared on disk.
#[test]
fn format_four_migrates_without_external_results() {
    let mut model = sample();
    model.geometry.meshes.push(SourceFile::of("plate.stl", b"mesh").unwrap().with_unit(Some("in".into())).unwrap());
    let current = bytes_of(&model);
    let older = package(&common::as_format(&parts(&current), 4));
    let (restored, original_format) = fieldcraft_io::read_versioned(&older).unwrap();
    assert_eq!(original_format, 4);
    assert_eq!(restored, model);
    assert_eq!(bytes_of(&restored), current);
    assert_eq!(fieldcraft_io::format_of(Cursor::new(&current)), Some(fieldcraft_io::FORMAT_VERSION));

    let with_display = with_manifest(&older, |m| m["external_view"] = json!({"frame": 0}));
    assert!(read(&with_display).unwrap_err().to_string().contains("cannot carry external_view"));
    let with_frames = with_manifest(&older, |m| m["parts"]["external.bin"] = json!({"bytes": 0, "sha256": fieldcraft_io::sha256_hex(&[])}));
    assert!(read(&with_frames).unwrap_err().to_string().contains("unexpected part `external.bin`"));
}

/// Format 4: a mesh read in a unit of its own keeps it; millimetres write nothing; a unit symbol
/// that cannot be one is refused.
#[test]
fn a_mesh_unit_round_trips() {
    let mut f = sample();
    f.geometry.meshes = vec![
        SourceFile::of("/abs/part.stl", b"stl bytes").unwrap().with_unit(Some("in".into())).unwrap(),
        SourceFile::of("/abs/tet.3mf", b"3mf bytes").unwrap(),
    ];
    let bytes = bytes_of(&f);
    let back = read(&bytes).unwrap();
    assert_eq!(back.geometry.meshes[0].unit(), Some("in"));
    assert_eq!(back.geometry.meshes[1].unit(), None);
    assert_eq!(back.geometry.meshes[0].with_path("moved/part.stl").unwrap().unit(), Some("in"), "a moved file keeps its unit");
    let manifest = String::from_utf8(parts(&bytes)[0].1.clone()).unwrap();
    assert_eq!(manifest.matches("\"unit\"").count(), 1, "{manifest}");
    for bad in ["", "a b", "x\n", &"m".repeat(17)] {
        assert!(SourceFile::of("p.stl", b"x").unwrap().with_unit(Some(bad.to_string())).is_err(), "{bad:?}");
    }
}

#[test]
fn round_trip_keeps_everything_and_bytes_are_stable() {
    let f = sample();
    let bytes = bytes_of(&f);
    let back = read(&bytes).unwrap();
    assert_eq!(back, f);
    assert_eq!(back.model.node(42).unwrap().xyz[0].to_bits(), (-0.0f64).to_bits(), "signed zero survives");
    assert_eq!(bytes_of(&back), bytes, "the same model gives the same bytes");

    // The parts, in order, all stored as plain bytes.
    let names: Vec<String> = parts(&bytes).into_iter().map(|(n, _)| n).collect();
    assert_eq!(names, ["fieldcraft.json", "model.json", "mesh.bin", "journal.json"]);
    let ps = parts(&bytes);
    let manifest: Value = serde_json::from_slice(&ps[0].1).unwrap();
    assert_eq!(manifest["format"], fieldcraft_io::FORMAT);
    assert_eq!(manifest["geometry"]["design"]["path"], "parts/plate.solidcraft");
    let model_text = String::from_utf8(ps[1].1.clone()).unwrap();
    assert!(model_text.contains("\"Steel\"") && !model_text.contains("\"nodes\""), "{model_text}");
    let journal_text = String::from_utf8(ps[3].1.clone()).unwrap();
    assert_eq!(journal_text.lines().count(), 4, "one command per line: {journal_text}");

    // An empty model too.
    let empty = ModelFile::default();
    assert_eq!(read(&bytes_of(&empty)).unwrap(), empty);
}

/// Hydrostatic, bearing and remote loads are saved and read back unchanged.
#[test]
fn assembly_loads_round_trip() {
    use fieldcraft_model::Load;
    let mut f = sample();
    let set = || "all".to_string();
    let loads = [
        ("water", Load::HydrostaticPressure { set: set(), density: 1000.0, level: 0.25, gravity: None, up: Some([0.0, 0.0, 1.0]) }),
        ("pin", Load::BearingLoad { set: set(), origin: [0.0, 0.5, 0.5], axis: [1.0, 0.0, 0.0], force: [0.0, 0.0, -10.0] }),
        ("far", Load::RemoteLoad { set: set(), point: [2.0, 0.5, 0.5], force: [0.0, 1.0, 0.0], moment: [0.0, 0.0, 3.0] }),
    ];
    for (name, load) in loads {
        f.model.add_load(name, load).unwrap();
    }
    let bytes = bytes_of(&f);
    let back = read(&bytes).unwrap();
    assert_eq!(back, f);
    assert_eq!(bytes_of(&back), bytes, "the same model gives the same bytes");
}

#[test]
fn a_definition_change_changes_only_its_lines() {
    let f = sample();
    let mut g = f.clone();
    let alu = serde_json::from_value(json!({"elastic": {"type": "isotropic", "young": 70000.0, "poisson": 0.33}})).unwrap();
    g.model.add_material("Aluminium", alu).unwrap();
    let (a, b) = (parts(&bytes_of(&f)), parts(&bytes_of(&g)));
    assert_eq!(a[2].1, b[2].1, "the mesh is unchanged");
    let (ta, tb) = (String::from_utf8(a[1].1.clone()).unwrap(), String::from_utf8(b[1].1.clone()).unwrap());
    let removed = ta.lines().filter(|l| !tb.lines().any(|m| m == *l)).count();
    assert_eq!(removed, 0, "adding a material only adds lines:\n{ta}\n---\n{tb}");
}

#[test]
fn hostile_files_are_refused_cleanly() {
    let good = bytes_of(&sample());
    let mesh_bin = parts(&good)[2].1.clone();

    // Truncated anywhere.
    for cut in (0..good.len()).step_by(7).chain([good.len() - 1]) {
        assert!(read(&good[..cut]).is_err(), "cut at {cut}");
    }
    // A flipped byte anywhere is caught by a checksum or a check.
    for at in (0..good.len()).step_by(11) {
        let mut b = good.clone();
        b[at] ^= 0x5a;
        if let Ok(f) = read(&b) {
            // Only bytes outside every part's content (ZIP metadata the reader ignores) may flip.
            assert_eq!(f, sample(), "byte {at}");
        }
    }

    // Not a model file at all.
    for junk in [&b""[..], b"PK", b"PK\x03\x04garbage", b"{\"format\": \"fieldcraft/1\"}", &[0u8; 4096]] {
        assert!(matches!(read(junk), Err(Error::Invalid(_))), "{junk:?}");
    }

    // Wrong and later versions. A later format is refused for its version even when it holds
    // fields and parts this version does not know (which would otherwise be the first error).
    let later = format!("fieldcraft/{}", fieldcraft_io::FORMAT_VERSION + 1);
    let newer = with_manifest(&good, |m| m["format"] = json!(later));
    assert!(matches!(read(&newer), Err(Error::Version(_))));
    let newer_fields = with_manifest(&good, |m| {
        m["format"] = json!(later);
        m["generator"] = json!("FieldCraft 9.0.0");
        m["colour"] = json!("red");
        m["parts"]["results.bin"] = json!({"bytes": 1, "sha256": "0".repeat(64)});
    });
    let mut ps = parts(&newer_fields);
    ps.push(("results.bin".into(), b"r".to_vec()));
    ps[1].1 = br#"{"units": "m-kg-s-N-Pa", "temperature_scale": "kelvin"}"#.to_vec();
    match read(&package(&ps)) {
        Err(Error::Version(m)) => {
            assert!(m.contains("made by FieldCraft 9.0.0") && m.contains(&format!("format {}", fieldcraft_io::FORMAT_VERSION + 1)), "{m}");
            assert!(m.contains("Update FieldCraft"), "{m}");
        }
        other => panic!("{other:?}"),
    }
    for f in [json!("solidcraft/16"), json!(null), json!(1), json!("fieldcraft/"), json!("fieldcraft/0"), json!("fieldcraft/two")] {
        let b = with_manifest(&good, |m| m["format"] = f.clone());
        assert!(matches!(read(&b), Err(Error::Invalid(_))), "{f}");
    }
    let extra = with_manifest(&good, |m| m["colour"] = json!("red"));
    assert!(read(&extra).is_err());

    // Bad checksums: a part that differs from its manifest entry.
    let mut ps = parts(&good);
    ps[2].1[60] ^= 1;
    assert!(read(&package(&ps)).unwrap_err().to_string().contains("damaged"));
    let bad_hash = with_manifest(&good, |m| m["parts"]["model.json"]["sha256"] = json!("0".repeat(64)));
    assert!(read(&bad_hash).unwrap_err().to_string().contains("damaged"));
    let bad_geometry_hash = with_manifest(&good, |m| m["geometry"]["design"]["sha256"] = json!("XYZ"));
    assert!(read(&bad_geometry_hash).is_err());
    let bad_path = with_manifest(&good, |m| m["geometry"]["design"]["path"] = json!("a\u{0}b"));
    assert!(read(&bad_path).is_err());

    // Missing, extra and repeated parts.
    let mut ps = parts(&good);
    ps.remove(3);
    assert!(read(&package(&ps)).is_err());
    let mut ps = parts(&good);
    ps.push(("../evil".into(), b"x".to_vec()));
    assert!(read(&package(&ps)).is_err());

    // Mesh parts: huge counts, NaN, out of order, unknown kinds, trailing bytes.
    let mut huge = mesh_bin.clone();
    huge[8..16].copy_from_slice(&u64::MAX.to_le_bytes());
    assert!(matches!(read(&with_part(&good, "mesh.bin", huge)), Err(Error::Limit(_))));
    let mut many = mesh_bin.clone();
    many[8..16].copy_from_slice(&40_000_000u64.to_le_bytes());
    assert!(read(&with_part(&good, "mesh.bin", many)).unwrap_err().to_string().contains("too short"));
    let first_x = mesh::HEADER + 4;
    for bad in [f64::NAN, f64::INFINITY, -1e300] {
        let mut b = mesh_bin.clone();
        b[first_x..first_x + 8].copy_from_slice(&bad.to_le_bytes());
        assert!(read(&with_part(&good, "mesh.bin", b)).is_err(), "{bad}");
    }
    let mut swapped = mesh_bin.clone();
    swapped[mesh::HEADER..mesh::HEADER + 4].copy_from_slice(&5u32.to_le_bytes());
    assert!(read(&with_part(&good, "mesh.bin", swapped)).unwrap_err().to_string().contains("order"));
    let first_kind = mesh::HEADER + 10 * 28 + 4;
    let mut kind = mesh_bin.clone();
    kind[first_kind] = 99;
    assert!(read(&with_part(&good, "mesh.bin", kind)).unwrap_err().to_string().contains("unknown kind"));
    let mut trailing = mesh_bin.clone();
    trailing.push(0);
    assert!(read(&with_part(&good, "mesh.bin", trailing)).is_err());
    let mut magic = mesh_bin.clone();
    magic[7] = b'9';
    let e = read(&with_part(&good, "mesh.bin", magic)).unwrap_err();
    assert!(matches!(&e, Error::Version(m) if m.contains("mesh encoding `09`")), "{e}");
    let mut magic = mesh_bin.clone();
    magic[0] = b'X';
    assert!(matches!(read(&with_part(&good, "mesh.bin", magic)), Err(Error::Invalid(_))));

    // Model definitions that commands would refuse, and mesh data in the text part.
    for model in [
        json!({"materials": {"1bad": {}}}),
        json!({"sections": {"S": {"set": "nope", "material": "nope", "kind": {"type": "solid"}}}}),
        json!({"nodes": {"1": {"xyz": [0, 0, 0]}}}),
        json!({"display_units": "furlongs"}),
        json!({"units": "mm-t-s-N-MPa"}),
        json!({"display_units": {"preset": "mm-t-s-N-MPa", "overrides": {"length": "MPa"}}}),
    ] {
        let b = with_part(&good, "model.json", serde_json::to_vec(&model).unwrap());
        assert!(read(&b).is_err(), "{model}");
    }

    // A key given twice is an error in a current file, not the last one silently winning.
    let twice = with_part(&good, "model.json", br#"{"display_units": "mm-t-s-N-MPa", "display_units": "m-kg-s-N-Pa"}"#.to_vec());
    let e = read(&twice).unwrap_err();
    assert!(e.to_string().contains("duplicate field"), "{e}");
    let mut ps = parts(&good);
    let manifest = String::from_utf8(ps[0].1.clone()).unwrap();
    ps[0].1 = manifest.replacen("\"generator\"", "\"generator\": \"FieldCraft 0.0.1\",\n  \"generator\"", 1).into_bytes();
    assert!(read(&package(&ps)).unwrap_err().to_string().contains("duplicate field"));

    // Journals: not a list, entries without a command, unknown fields.
    for journal in [
        json!({}),
        json!([]),
        json!({"units": "mm-t-s-N-MPa", "commands": [{"params": {}}]}),
        json!({"units": "mm-t-s-N-MPa", "commands": [{"command": ""}]}),
        json!({"units": "mm-t-s-N-MPa", "commands": [{"command": "a.b", "when": 1}]}),
        json!({"units": "mm-t-s-N-MPa", "commands": [7]}),
        json!({"units": "furlongs", "commands": []}),
        json!({"commands": []}),
        json!({"units": "mm-t-s-N-MPa", "commands": [], "extra": 1}),
    ] {
        let b = with_part(&good, "journal.json", serde_json::to_vec(&journal).unwrap());
        assert!(read(&b).is_err(), "{journal}");
    }
    // A bare list (format 2's journal) in a format 3 file says what it lacks.
    let bare = with_part(&good, "journal.json", br#"[{"command": "model.check"}]"#.to_vec());
    let e = read(&bare).unwrap_err().to_string();
    assert!(e.contains("naming the units") && e.contains("bare list"), "{e}");
    let ok = with_part(&good, "journal.json", br#"{"units": "mm-t-s-N-MPa", "commands": [{"command": "model.check"}]}"#.to_vec());
    assert_eq!(read(&ok).unwrap().journal, vec![("model.check".to_string(), Value::Null)]);
}

#[test]
fn mesh_pyramid13_round_trips_without_changing_existing_kind_codes() {
    let prior_codes = [
        (ElementKind::Rod2, 1),
        (ElementKind::Beam2, 2),
        (ElementKind::Tri3, 3),
        (ElementKind::Tri6, 4),
        (ElementKind::Quad4, 5),
        (ElementKind::Quad8, 6),
        (ElementKind::Tet4, 7),
        (ElementKind::Tet10, 8),
        (ElementKind::Wedge6, 9),
        (ElementKind::Hex8, 10),
        (ElementKind::Hex20, 11),
        (ElementKind::Rod3, 12),
        (ElementKind::Pyramid5, 13),
        (ElementKind::Beam3, 14),
        (ElementKind::Pyramid13, 15),
    ];
    assert_eq!(mesh::KIND_CODES, prior_codes);
    let mut model = Model::default();
    for i in 1..=13 {
        model.set_node(i, [i as f64, 0.0, 0.0]).unwrap();
    }
    model.set_element(1, ElementKind::Pyramid5, (1..=5).collect()).unwrap();
    model.set_element(2, ElementKind::Pyramid13, (1..=13).collect()).unwrap();
    let bytes = mesh::encode(&model).unwrap();
    let mut decoded = Model::default();
    mesh::decode_into(&mut decoded, &bytes).unwrap();
    assert_eq!(decoded, model);
}

/// A beam's own orientation round-trips through `mesh.bin`; one on an element turned into a rod is refused.
#[test]
fn mesh_beam_orientation_round_trips_and_only_on_beams() {
    let mut model = Model::default();
    for i in 1..=3 {
        model.set_node(i, [i as f64, 0.0, 0.0]).unwrap();
    }
    model.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    model.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
    model.set_beam_orientation(2, [0.0, -0.0, 1.5]).unwrap();
    let bytes = mesh::encode(&model).unwrap();
    let mut decoded = Model::default();
    mesh::decode_into(&mut decoded, &bytes).unwrap();
    assert_eq!(decoded, model);
    assert_eq!(decoded.beam_orientation(2).map(|v| v.map(f64::to_bits)), Some([0.0, -0.0, 1.5].map(f64::to_bits)));
    assert_eq!(decoded.beam_orientation(1), None);
    // Element 2's kind byte (after element 1's record) as rod2.
    let mut rod = bytes.clone();
    let kind_at = mesh::HEADER + 3 * 28 + (4 + 1 + 2 * 4) + 4;
    assert_eq!(rod[kind_at], 2, "beam2's code");
    rod[kind_at] = 1;
    assert!(mesh::decode_into(&mut Model::default(), &rod).is_err());
}

/// A format 8 file whose mesh part is still MCMESH02 (saved before oriented beams) opens as the same
/// model with no oriented beams, and saves again as MCMESH03.
#[test]
fn a_format_eight_file_with_the_earlier_mesh_encoding_opens() {
    let f = sample();
    let current = bytes_of(&f);
    let (_, mesh) = parts(&current).into_iter().find(|(name, _)| name == "mesh.bin").unwrap();
    let earlier = with_part(&current, "mesh.bin", common::mesh_02(&mesh));
    let (back, format) = fieldcraft_io::read_versioned(&earlier).unwrap();
    assert_eq!(format, fieldcraft_io::FORMAT_VERSION);
    assert!(back.model.elements().values().all(|e| e.beam_orientation.is_none()));
    assert_eq!(back, f);
    assert_eq!(bytes_of(&back), current);
}

/// A model is saved as `.fc`; `.fc` and the earlier `.fieldcraft` name a model in any case, nothing else does.
#[test]
fn model_paths_are_fc_and_the_legacy_fieldcraft() {
    use std::path::Path;
    assert_eq!(fieldcraft_io::EXTENSION, "fc");
    assert_eq!(fieldcraft_io::MODEL_EXTENSIONS, ["fc", "fieldcraft"]);
    for model in ["a.fc", "a.FC", "dir/b.Fc", "a.fieldcraft", "a.FIELDCRAFT", "a.v6.fieldcraft"] {
        assert!(fieldcraft_io::is_model_path(Path::new(model)), "{model}");
    }
    for other in ["a", "fc", "a.fcstd", "a.f", "a.sc", "a.solidcraft", "a.fc.json", "a.fieldcraft.bak", ".fc"] {
        assert!(!fieldcraft_io::is_model_path(Path::new(other)), "{other}");
    }
}

#[test]
fn prior_results_version_is_detected_without_decoding_it() {
    use fieldcraft_io::results::{self, legacy::Decoded};
    assert_eq!(results::legacy::MAGIC, b"MCRSLT16");
    assert!(matches!(results::legacy::decode(b"MCRSLT09").unwrap(), Decoded::OtherVersion(version) if version == "MCRSLT09"));
}

#[test]
fn mesh_part_rejects_what_the_model_rejects() {
    let f = sample();
    let good = mesh::encode(&f.model).unwrap();
    // Decoding into a model that has a mesh already is refused.
    let mut m = f.model.clone();
    assert!(mesh::decode_into(&mut m, &good).is_err());
    // An element naming a missing node.
    let mut b = good.clone();
    let first_conn = mesh::HEADER + 10 * 28 + 5;
    b[first_conn..first_conn + 4].copy_from_slice(&1000u32.to_le_bytes());
    assert!(mesh::decode_into(&mut Model::default(), &b).is_err());
    // Every prefix fails without panicking.
    for cut in 0..good.len() {
        assert!(mesh::decode_into(&mut Model::default(), &good[..cut]).is_err(), "{cut}");
    }
    let mut back = f.model.without_mesh();
    mesh::decode_into(&mut back, &good).unwrap();
    assert_eq!(back, f.model);
}

/// The view's hidden items come back as written; a hostile hidden list is refused.
#[test]
fn the_view_state_round_trips_and_is_checked() {
    let f = sample();
    let back = read(&bytes_of(&f)).unwrap();
    assert_eq!(back.view, f.view);
    assert!(back.view.is_hidden(ItemKind::Datum, "Sym") && !back.view.is_hidden(ItemKind::Load, "Sym"));
    let bytes = bytes_of(&f);
    for bad in [json!([{"kind": "body", "name": ""}]), json!([{"kind": "nope", "name": "A"}]), json!("x")] {
        let mut ps = parts(&bytes);
        let mut manifest: Value = serde_json::from_slice(&ps[0].1).unwrap();
        manifest["view"]["hidden"] = bad.clone();
        ps[0].1 = serde_json::to_vec(&manifest).unwrap();
        assert!(read(&package(&ps)).is_err(), "{bad}");
    }
    let empty = View::default();
    let plain = write(&f.model, &f.geometry, &f.journal, &f.journal_header, &empty).unwrap();
    let manifest: Value = serde_json::from_slice(&parts(&plain)[0].1).unwrap();
    assert!(manifest.get("view").is_none(), "an empty view writes nothing: {manifest}");
}

/// A small heat transfer result of step `Heat` on nodes 1 to 3.
fn heat_result() -> fieldcraft_solver::HeatResult {
    fieldcraft_solver::HeatResult {
        step: "Heat".into(),
        nodes: vec![1, 2, 3],
        times: vec![0.0, 0.5],
        frames: vec![vec![293.15; 3], vec![300.0, 310.0, f64::NAN]],
        flux: vec![[1.0, 0.0, -0.0]; 3],
        elements: Vec::new(),
        reaction: vec![0.0, -2.5, 0.0],
        loads: vec![fieldcraft_solver::heat::LoadFlow { name: "Film".into(), kind: "convection".into(), heat: 1.5 }],
        applied_total: 1.5,
        reaction_total: -2.5,
        stats: Default::default(),
        warnings: vec!["a note".into()],
        table_ranges: Vec::new(),
        history: None,
    }
}

fn with_results(f: &ModelFile, results: &[(&str, fieldcraft_io::results::StoredRef<'_>)]) -> Vec<u8> {
    let extras = fieldcraft_io::Extras { results: results.to_vec(), ..Default::default() };
    fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &extras).unwrap()
}

/// A format 6 file of `f` whose `results.bin` holds `results` in the results encoding current before format 7.
fn with_legacy_results(f: &ModelFile, results: &[(&str, fieldcraft_io::results::StoredRef<'_>)]) -> Vec<u8> {
    let legacy = common::legacy::encode(results).unwrap();
    let mut ps = common::as_format(&parts(&with_results(f, &[])), 6);
    let mut manifest: Value = serde_json::from_slice(&ps[0].1).unwrap();
    manifest["parts"]["results.bin"] = json!({"bytes": legacy.len(), "sha256": fieldcraft_io::sha256_hex(&legacy)});
    ps[0].1 = serde_json::to_vec(&manifest).unwrap();
    ps.push(("results.bin".to_string(), legacy));
    package(&ps)
}

fn unchecked_heat_results_part(name: &str, definition: [u8; 32], valid: &fieldcraft_solver::HeatResult, payload: &[u8]) -> Vec<u8> {
    use fieldcraft_io::results::{SolvedRef, StoredRef};
    let result = fieldcraft_solver::StepResult::Heat(valid.clone());
    let mut bytes = common::legacy::encode(&[(name, StoredRef { definition, result: SolvedRef::Implicit(&result) })]).unwrap();
    let valid_payload = fieldcraft_io::codec::encode(valid).unwrap();
    let payload_at = bytes.len() - valid_payload.len();
    bytes.truncate(payload_at - 8);
    bytes.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    bytes.extend_from_slice(payload);
    bytes
}

/// Every bit of `results`, as the legacy encoding lays them out (positional, floats as their bits).
fn bits_of(results: &[fieldcraft_io::results::Stored]) -> Vec<u8> {
    let refs: Vec<(&str, fieldcraft_io::results::StoredRef<'_>)> = results
        .iter()
        .map(|s| (s.result.step(), fieldcraft_io::results::StoredRef { definition: s.definition, result: s.result.as_ref() }))
        .collect();
    common::legacy::encode(&refs).unwrap()
}

/// Saving a file with `result` for `step` is refused, naming the step and `reason`: what reading refuses is not written.
fn assert_encode_refused(step: &str, result: fieldcraft_io::results::SolvedRef<'_>, reason: &str) {
    let f = sample();
    let extras =
        fieldcraft_io::Extras { results: vec![(step, fieldcraft_io::results::StoredRef { definition: [7; 32], result })], ..Default::default() };
    let error = fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &extras).unwrap_err();
    let Error::Invalid(message) = error else { panic!("expected an invalid result, got {error}") };
    assert!(message.contains(&format!("the result of step `{step}`")), "{message}");
    assert!(message.contains(reason), "{message}");
}

/// The results part: kept bit for bit with its definition hash, listed in the manifest, checked
/// as hostile input; one of another results encoding leaves the file openable without it.
#[test]
fn results_round_trip_and_hostile_results_are_refused() {
    use fieldcraft_io::results::{self, Solved, SolvedRef, StoredRef};
    let f = sample();
    let heat = fieldcraft_solver::StepResult::Heat(heat_result());
    let hash = [7u8; 32];
    let bytes = with_legacy_results(&f, &[("Heat", StoredRef { definition: hash, result: SolvedRef::Implicit(&heat) })]);
    let back = read(&bytes).unwrap();
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].definition, hash);
    let Solved::Implicit(fieldcraft_solver::StepResult::Heat(h)) = &back.results[0].result else { panic!() };
    assert!(h.frames[1][2].is_nan() && h.flux[0][2].to_bits() == (-0.0f64).to_bits(), "every bit kept");
    assert_eq!(h.loads, heat_result().loads);
    assert_eq!((h.nodes.clone(), h.times.clone(), h.warnings.clone()), (vec![1, 2, 3], vec![0.0, 0.5], vec!["a note".to_string()]));
    let names: Vec<String> = parts(&bytes).into_iter().map(|(n, _)| n).collect();
    assert_eq!(names, ["fieldcraft.json", "model.json", "mesh.bin", "journal.json", "results.bin"]);
    let manifest: Value = serde_json::from_slice(&parts(&bytes)[0].1).unwrap();
    let rb = parts(&bytes)[4].1.clone();
    assert_eq!(manifest["parts"]["results.bin"], json!({"bytes": rb.len(), "sha256": fieldcraft_io::sha256_hex(&rb)}));
    assert_eq!(&rb[..8], results::legacy::MAGIC);
    // Read back and written again (packed now), the same results.
    let again: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    // Compared as the legacy encoding's bytes: every float bit for bit, NaN payloads and signs included.
    assert_eq!(bits_of(&read(&with_results(&back, &again)).unwrap().results), bits_of(&back.results), "written back packed, the same results");
    // Without results the part is not written.
    assert_eq!(parts(&bytes_of(&f)).len(), 4);

    // Hostile results parts (their manifest entries fixed, so the part's own checks run).
    let refused = |b: Vec<u8>, what: &str| {
        let e = read(&with_part(&bytes, "results.bin", b)).unwrap_err();
        assert!(matches!(e, Error::Invalid(_) | Error::Limit(_)), "{what}: {e}");
        e.to_string()
    };
    for cut in (0..rb.len()).step_by(5) {
        refused(rb[..cut].to_vec(), &format!("cut at {cut}"));
    }
    let mut trailing = rb.clone();
    trailing.push(0);
    assert!(refused(trailing, "trailing").contains("trailing"));
    let mut many = rb.clone();
    many[8..12].copy_from_slice(&(results::MAX_STEPS as u32 + 1).to_le_bytes());
    assert!(matches!(read(&with_part(&bytes, "results.bin", many)), Err(Error::Limit(_))));
    let mut long_name = rb.clone();
    long_name[12..20].copy_from_slice(&u64::MAX.to_le_bytes());
    refused(long_name, "a name longer than the part");
    let kind_at = 12 + 8 + 4 + 32;
    let mut kind = rb.clone();
    kind[kind_at] = 10;
    assert!(refused(kind, "kind").contains("unknown kind"));
    let mut wrong_kind = rb.clone();
    wrong_kind[kind_at] = 4;
    assert!(refused(wrong_kind, "a heat result read as a fluid one").contains("damaged"));
    let mut payload_len = rb.clone();
    payload_len[kind_at + 1..kind_at + 9].copy_from_slice(&(1u64 << 40).to_le_bytes());
    refused(payload_len, "a payload longer than the part");
    let mut name = rb.clone();
    name[20] = b'1';
    refused(name, "a step name commands refuse");
    // A result that names another step, and one whose nodes do not ascend.
    let other = fieldcraft_solver::StepResult::Heat(fieldcraft_solver::HeatResult { step: "Other".into(), ..heat_result() });
    let wrong = common::legacy::encode(&[("Other", StoredRef { definition: hash, result: SolvedRef::Implicit(&other) })]).unwrap();
    let mut renamed = wrong.clone();
    renamed[20..25].copy_from_slice(b"Otxer");
    assert!(refused(renamed, "renamed").contains("step `Other`'s"));
    let unsorted = fieldcraft_solver::HeatResult { nodes: vec![3, 2, 1], ..heat_result() };
    let payload = fieldcraft_io::codec::encode(&unsorted).unwrap();
    let valid_heat = heat_result();
    let b = unchecked_heat_results_part("Heat", hash, &valid_heat, &payload);
    assert!(refused(b, "unsorted").contains("do not ascend"));
    let short = fieldcraft_solver::HeatResult { frames: vec![vec![1.0; 3], vec![1.0; 2]], ..heat_result() };
    let payload = fieldcraft_io::codec::encode(&short).unwrap();
    let b = unchecked_heat_results_part("Heat", hash, &valid_heat, &payload);
    assert!(refused(b, "a frame too short").contains("2 values for 3"));
    let short = fieldcraft_solver::StepResult::Heat(short);
    assert_encode_refused("Heat", SolvedRef::Implicit(&short), "a temperature frame has 2 values for 3");
    let explicit = fieldcraft_explicit::ExplicitResult {
        step: "Explicit".into(),
        nodes: vec![2, 1],
        elements: Vec::new(),
        frames: Vec::new(),
        history: Default::default(),
        controlling: Vec::new(),
        initial_increment: 0.0,
        increments: 0,
        time: 0.0,
        completed: true,
        total_mass: 0.0,
        energy: Default::default(),
        initial_kinetic: 0.0,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        warnings: Vec::new(),
    };
    assert_encode_refused("Explicit", SolvedRef::Explicit(&explicit), "node or element labels do not ascend");
    assert_encode_refused("Heat", SolvedRef::Implicit(&other), "step `Heat` is step `Other`'s");

    let static_result = fieldcraft_solver::StaticResult {
        step: "Static".into(),
        nodes: vec![1],
        displacement: Vec::new(),
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: Vec::new(),
        von_mises: Vec::new(),
        elements: Vec::new(),
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [0.0; 3],
        reaction_total: [0.0; 3],
        stats: Default::default(),
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    };
    let static_step = fieldcraft_solver::StepResult::Static(static_result.clone());
    assert_encode_refused("Static", SolvedRef::Implicit(&static_step), "the displacement has 0 values for 1");

    let valid_end_state = fieldcraft_solver::nonlinear::EndState {
        u: vec![0.0; 3],
        external: vec![0.0; 3],
        dead_external: vec![0.0; 3],
        internal: vec![0.0; 3],
        ..Default::default()
    };
    let base_nonlinear = fieldcraft_solver::StaticResult {
        displacement: vec![[0.0; 3]],
        stats: fieldcraft_solver::Stats { dofs: 3, ..Default::default() },
        nonlinear: Some(fieldcraft_solver::nonlinear::History { end_state: valid_end_state, ..Default::default() }),
        ..static_result
    };
    for (mutate, want) in [
        (
            (|es: &mut fieldcraft_solver::nonlinear::EndState| {
                es.dead_external.pop().unwrap();
            }) as fn(&mut fieldcraft_solver::nonlinear::EndState),
            "the end state's dead external forces has 2 values for 3",
        ),
        (
            |es| {
                es.external.pop().unwrap();
            },
            "the end state's external forces has 2 values for 3",
        ),
        (
            |es| {
                es.internal.pop().unwrap();
            },
            "the end state's internal forces has 2 values for 3",
        ),
        (
            |es| {
                es.temperatures = Some((vec![1.0], Vec::new()));
            },
            "the end state's temperature offsets has 0 values for 1",
        ),
    ] {
        let mut bad = base_nonlinear.clone();
        mutate(&mut bad.nonlinear.as_mut().unwrap().end_state);
        let bad_step = fieldcraft_solver::StepResult::Static(bad);
        assert_encode_refused("Static", SolvedRef::Implicit(&bad_step), want);
    }
    let mut bad_frame_rp = base_nonlinear.clone();
    bad_frame_rp.reference_points = vec![fieldcraft_solver::PointResult { name: "RP".into(), label: 99, displacement: [0.0; 6], reaction: [0.0; 6] }];
    bad_frame_rp.nonlinear.as_mut().unwrap().frames.push(fieldcraft_solver::nonlinear::Frame {
        load_factor: 1.0,
        displacement: vec![[0.0; 3]],
        reaction: Vec::new(),
        reference_points: Vec::new(),
        stress: Vec::new(),
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
        element_plastic_strain: Vec::new(),
    });
    let bad_step = fieldcraft_solver::StepResult::Static(bad_frame_rp);
    assert_encode_refused("Static", SolvedRef::Implicit(&bad_step), "a frame's reference points has 0 values for 1");

    let frequency_result = fieldcraft_solver::FrequencyResult {
        step: "Frequency".into(),
        nodes: vec![1],
        reference_points: Vec::new(),
        modes: vec![fieldcraft_solver::Mode {
            eigenvalue: 1.0,
            frequency: 1.0,
            shape: Vec::new(),
            rotation: Vec::new(),
            participation: [0.0; 3],
            effective_mass: [0.0; 3],
            point_shape: Vec::new(),
            rotation_participation: [0.0; 3],
            rotation_effective_mass: [0.0; 3],
        }],
        total_mass: 1.0,
        stats: Default::default(),
        warnings: Vec::new(),
        total_mass_axis: [1.0; 3],
        center_of_mass: [0.0; 3],
        total_inertia: [0.0; 3],
    };
    let frequency_step = fieldcraft_solver::StepResult::Frequency(frequency_result);
    assert_encode_refused("Frequency", SolvedRef::Implicit(&frequency_step), "a mode's shape has 0 values for 1");
    let twice = [("Heat", StoredRef { definition: hash, result: SolvedRef::Implicit(&heat) }); 2];
    assert!(common::legacy::encode(&twice).is_err());

    // Another results encoding: the model opens without them, saying why.
    let mut later = rb.clone();
    later[6..8].copy_from_slice(b"99");
    let f2 = read(&with_part(&bytes, "results.bin", later)).unwrap();
    assert!(f2.results.is_empty());
    assert!(f2.results_note.as_deref().is_some_and(|n| n.contains("MCRSLT99") && n.contains("solve again")), "{:?}", f2.results_note);
    let mut magic = rb.clone();
    magic[0] = b'X';
    refused(magic, "not a results part");

    // The part must be listed, and listed parts must be there; older formats hold none.
    let mut ps = parts(&bytes_of(&f));
    ps.push(("results.bin".into(), rb.clone()));
    assert!(read(&package(&ps)).unwrap_err().to_string().contains("unexpected part"));
    let mut ps = parts(&bytes);
    ps.pop();
    assert!(read(&package(&ps)).is_err());
    let unknown = with_manifest(&bytes, |m| m["parts"]["notes.txt"] = json!({"bytes": 1, "sha256": "0".repeat(64)}));
    assert!(read(&unknown).unwrap_err().to_string().contains("unexpected part"));
}

/// A mode of load factor `lambda`: a buckling mode has no frequency, participation or mass.
fn buckling_mode(lambda: f64) -> fieldcraft_solver::Mode {
    fieldcraft_solver::Mode {
        eigenvalue: lambda,
        frequency: 0.0,
        shape: vec![[0.0, 0.0, 0.0], [1.0, 0.0, -0.5], [0.25, 0.0, 0.0]],
        rotation: Vec::new(),
        participation: [0.0; 3],
        effective_mass: [0.0; 3],
        point_shape: vec![[0.0; 6]],
        rotation_participation: [0.0; 3],
        rotation_effective_mass: [0.0; 3],
    }
}

/// A small buckling result of step `Buckle` on nodes 1 to 3, with one reference point.
fn buckling_result() -> fieldcraft_solver::BucklingResult {
    fieldcraft_solver::BucklingResult {
        step: "Buckle".into(),
        nodes: vec![1, 2, 3],
        reference_points: vec![("Ref".into(), 99)],
        modes: vec![buckling_mode(12.5), buckling_mode(40.25)],
        stats: fieldcraft_solver::Stats { dofs: 9, equations: 6, factor_entries: 21, lanczos_vectors: 8 },
        warnings: vec!["a note".into()],
        found: fieldcraft_solver::Buckling { negative: vec![-30.0], shift: Some(2.0), below_shift: Some(1) },
    }
}

/// Kind 1 as the results encoding writes it: a frequency result with its 6-DOF
/// inertia fields and an optional `buckling` field (`Some` for a buckling step).
#[derive(serde::Serialize)]
struct LegacyFrequency {
    step: String,
    nodes: Vec<u32>,
    reference_points: Vec<(String, u32)>,
    modes: Vec<fieldcraft_solver::Mode>,
    total_mass: f64,
    stats: fieldcraft_solver::Stats,
    warnings: Vec<String>,
    total_mass_axis: [f64; 3],
    center_of_mass: [f64; 3],
    total_inertia: [f64; 3],
    buckling: Option<fieldcraft_solver::Buckling>,
}

/// The kind 1 payload of `r`'s fields, with the given last field and total mass.
fn legacy_payload(r: &fieldcraft_solver::BucklingResult, buckling: Option<fieldcraft_solver::Buckling>, total_mass: f64) -> Vec<u8> {
    let legacy = LegacyFrequency {
        step: r.step.clone(),
        nodes: r.nodes.clone(),
        reference_points: r.reference_points.clone(),
        modes: r.modes.clone(),
        total_mass,
        stats: r.stats.clone(),
        warnings: r.warnings.clone(),
        total_mass_axis: [0.0; 3],
        center_of_mass: [0.0; 3],
        total_inertia: [0.0; 3],
        buckling,
    };
    fieldcraft_io::codec::encode(&legacy).unwrap()
}

/// A results part of one step whose result of `kind` is `payload`.
fn results_part(name: &str, kind: u8, payload: &[u8]) -> Vec<u8> {
    let mut out = fieldcraft_io::results::legacy::MAGIC.to_vec();
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(name.len() as u64).to_le_bytes());
    out.extend_from_slice(name.as_bytes());
    out.extend_from_slice(&[0; 32]);
    out.push(kind);
    out.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    out.extend_from_slice(payload);
    out
}

/// A buckling step's result has a type of its own (#174) and is saved in the results encoding older
/// versions read: kind 1, the frequency layout with its last field set. Files written before the
/// type existed open their buckling steps as buckling results, and frequency results stay frequency.
#[test]
fn buckling_results_round_trip_and_old_files_open_as_buckling_results() {
    use fieldcraft_io::results::{self, Solved, SolvedRef, StoredRef, legacy::Decoded};
    use fieldcraft_solver::{FrequencyResult, StepResult};
    let want = buckling_result();
    let result = StepResult::Buckling(want.clone());
    let hash = [3u8; 32];
    let f = sample();
    // A format 6 file's buckling result reads back as the same type, bit for bit.
    let bytes = with_legacy_results(&f, &[("Buckle", StoredRef { definition: hash, result: SolvedRef::Implicit(&result) })]);
    let back = read(&bytes).unwrap();
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].result, Solved::Implicit(result.clone()));
    let again: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    // Compared as the legacy encoding's bytes: every float bit for bit, NaN payloads and signs included.
    assert_eq!(bits_of(&read(&with_results(&back, &again)).unwrap().results), bits_of(&back.results), "written back packed, the same results");
    // The version of the encoding did not change, and the payload is what older versions wrote.
    let part = parts(&bytes)[4].1.clone();
    assert_eq!(&part[..8], results::legacy::MAGIC);
    let kind_at = 12 + 8 + "Buckle".len() + 32;
    assert_eq!(part[kind_at], 1, "a buckling result is kind 1");
    let payload = part[kind_at + 9..].to_vec();
    assert_eq!(payload, legacy_payload(&want, Some(want.found.clone()), 0.0));

    // A part an older version wrote for a buckling step opens as a buckling result.
    let old = results_part("Buckle", 1, &legacy_payload(&want, Some(want.found.clone()), 0.0));
    let Decoded::Results(opened) = results::legacy::decode(&old).unwrap() else { panic!("results") };
    assert_eq!(opened.len(), 1);
    assert_eq!(opened[0].result, Solved::Implicit(result.clone()));
    // With the last field empty it is a frequency result, as before.
    let frequency = FrequencyResult {
        step: "Buckle".into(),
        nodes: want.nodes.clone(),
        reference_points: want.reference_points.clone(),
        modes: want.modes.clone(),
        total_mass: 7.5,
        stats: want.stats.clone(),
        warnings: want.warnings.clone(),
        total_mass_axis: [0.0; 3],
        center_of_mass: [0.0; 3],
        total_inertia: [0.0; 3],
    };
    let old = results_part("Buckle", 1, &legacy_payload(&want, None, 7.5));
    let Decoded::Results(opened) = results::legacy::decode(&old).unwrap() else { panic!("results") };
    let frequency = StepResult::Frequency(frequency);
    assert_eq!(opened[0].result, Solved::Implicit(frequency.clone()));
    // ... and a frequency result is still written in the bytes it always had.
    let written = common::legacy::encode(&[("Buckle", StoredRef { definition: [0; 32], result: SolvedRef::Implicit(&frequency) })]).unwrap();
    assert_eq!(written, old);

    // Hostile: a part cut anywhere is an error; damaged bytes are an error or a result, never a panic.
    let whole = results_part("Buckle", 1, &payload);
    for cut in 0..whole.len() {
        assert!(results::legacy::decode(&whole[..cut]).is_err(), "cut at {cut}");
    }
    for at in 0..payload.len() {
        for byte in [0x00u8, 0x02, 0x7F, 0xFF] {
            let mut damaged = payload.clone();
            damaged[at] = byte;
            let _ = results::legacy::decode(&results_part("Buckle", 1, &damaged));
        }
    }
    let mut extra = payload.clone();
    extra.push(0);
    assert!(results::legacy::decode(&results_part("Buckle", 1, &extra)).unwrap_err().to_string().contains("damaged"));
    // What reading relies on is checked for a buckling result as for a frequency one.
    let mut short = want.clone();
    short.modes[1].shape.pop();
    let short = StepResult::Buckling(short);
    // Refused when written (#1157), as it is when read.
    assert_encode_refused("Buckle", SolvedRef::Implicit(&short), "2 values for 3");
    let mut unsorted = want.clone();
    unsorted.nodes = vec![3, 2, 1];
    let unsorted = StepResult::Buckling(unsorted);
    assert_encode_refused("Buckle", SolvedRef::Implicit(&unsorted), "do not ascend");
    // In a model file, a damaged buckling result is a refused file, not a panic.
    let mut cut = part.clone();
    cut.truncate(part.len() - 5);
    assert!(matches!(read(&with_part(&bytes, "results.bin", cut)), Err(Error::Invalid(_))));
}

/// Saved views, the current one and renders round trip in the manifest's `view`, in the commands'
/// parameter shapes, outside the model part; references and names are checked.
#[test]
fn saved_views_round_trip_and_are_checked() {
    use fieldcraft_io::views::{ResultsSetup, SavedView};
    let mut f = sample();
    let camera = json!({"yaw": -70, "pitch": 18, "fit": true}).as_object().cloned();
    let contour = json!({"field": "temperature", "range": {"min": 25, "max": 45}}).as_object().cloned();
    let slice = json!({"axis": "x", "position": 14.9}).as_object().cloned();
    f.view.views = vec![SavedView {
        name: "Cutaway".into(),
        units: DisplaySystem::default(),
        camera,
        external_camera: false,
        results: Some(ResultsSetup { step: "Flow".into(), contour, slice, frame: Some(10), ..ResultsSetup::default() }),
    }];
    f.view.current = Some("Cutaway".into());
    f.view.renders = vec![fieldcraft_io::views::Render {
        name: "Airflow clip".into(),
        view: "Cutaway".into(),
        caption: Some("AIO radiator".into()),
        ..Default::default()
    }];
    let bytes = bytes_of(&f);
    let back = read(&bytes).unwrap();
    assert_eq!(back.view, f.view);
    let manifest: Value = serde_json::from_slice(&parts(&bytes)[0].1).unwrap();
    assert_eq!(manifest["view"]["renders"][0]["fps"], 12);
    assert_eq!(manifest["view"]["renders"][0]["frames"], "all");
    let manifest: Value = serde_json::from_slice(&parts(&bytes)[0].1).unwrap();
    assert_eq!(manifest["view"]["current"], "Cutaway");
    assert_eq!(manifest["view"]["views"][0]["units"], "mm-t-s-N-MPa");
    assert_eq!(manifest["view"]["views"][0]["results"]["contour"]["range"]["max"], 45);
    // The model part does not change with the view: it is outside the definition.
    assert_eq!(parts(&bytes)[1].1, parts(&bytes_of(&sample()))[1].1);
    for (what, key, value) in [
        ("a current view not saved", "current", json!("Nope")),
        ("an unknown key in a view", "views", json!([{"name": "V", "units": "mm-t-s-N-MPa", "zoom": 2}])),
        ("a view with a bad step", "views", json!([{"name": "V", "units": "mm-t-s-N-MPa", "results": {"step": ""}}])),
        ("a view without units", "views", json!([{"name": "V"}])),
        ("two views of one name", "views", json!([{"name": "V", "units": "mm-t-s-N-MPa"}, {"name": "V", "units": "mm-t-s-N-MPa"}])),
        ("a render of a view not saved", "renders", json!([{"name": "R", "view": "Nope"}])),
        ("a render at 0 fps", "renders", json!([{"name": "R", "view": "Cutaway", "fps": 0}])),
        ("a render as mp4", "renders", json!([{"name": "R", "view": "Cutaway", "format": "mp4"}])),
    ] {
        let b = with_manifest(&bytes, |m| m["view"][key] = value.clone());
        assert!(read(&b).is_err(), "{what}");
    }
}

/// Geometry files embedded as parts: listed with their hashes, referenced from `geometry`, each
/// once; a copy no file names, a name the manifest does not list or bytes that are not the file
/// are refused.
#[test]
fn embedded_geometry_round_trips_and_is_checked() {
    let mut f = sample();
    let design = b"design bytes".to_vec();
    let mesh_file = b"3mf bytes".to_vec();
    // The same mesh imported twice is embedded once.
    f.geometry.meshes.push(SourceFile::of("/other/tet.3mf", &mesh_file).unwrap());
    let embed = [(fieldcraft_io::sha256_hex(&design), design.as_slice()), (fieldcraft_io::sha256_hex(&mesh_file), mesh_file.as_slice())]
        .into_iter()
        .collect();
    let extras = fieldcraft_io::Extras { embed, ..Default::default() };
    let bytes = fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &extras).unwrap();
    let names: Vec<String> = parts(&bytes).into_iter().map(|(n, _)| n).collect();
    assert_eq!(names, ["fieldcraft.json", "model.json", "mesh.bin", "journal.json", "geometry/plate.solidcraft", "geometry/tet.3mf"]);
    let back = read(&bytes).unwrap();
    assert_eq!(back.geometry.design.as_ref().unwrap().embedded(), Some("geometry/plate.solidcraft"));
    assert_eq!(back.geometry.design.as_ref().unwrap().path(), "parts/plate.solidcraft", "the reference stays");
    assert!(back.geometry.meshes.iter().all(|m| m.embedded() == Some("geometry/tet.3mf")));
    assert_eq!(back.embedded.get(&fieldcraft_io::sha256_hex(&design)), Some(&design));
    assert_eq!(back.embedded.len(), 2);
    // Without embedding, the references only.
    assert!(read(&bytes_of(&back)).unwrap().geometry.design.unwrap().embedded().is_none());

    // Two files of one name get two parts.
    let mut g = sample();
    g.geometry.meshes = vec![SourceFile::of("a/plate.solidcraft", b"other").unwrap()];
    let embed = [(fieldcraft_io::sha256_hex(&design), design.as_slice()), (fieldcraft_io::sha256_hex(b"other"), &b"other"[..])].into_iter().collect();
    let b = fieldcraft_io::write_with(
        &g.model,
        &g.geometry,
        &g.journal,
        &g.journal_header,
        &g.view,
        &fieldcraft_io::Extras { embed, ..Default::default() },
    )
    .unwrap();
    let names: Vec<String> = parts(&b).into_iter().map(|(n, _)| n).collect();
    assert!(names.contains(&"geometry/plate.solidcraft".to_string()) && names.contains(&"geometry/plate-2.solidcraft".to_string()), "{names:?}");
    // Bytes that are not the file's content are not embedded.
    let wrong = [(fieldcraft_io::sha256_hex(&design), &b"tampered"[..])].into_iter().collect();
    assert!(
        fieldcraft_io::write_with(
            &g.model,
            &g.geometry,
            &g.journal,
            &g.journal_header,
            &g.view,
            &fieldcraft_io::Extras { embed: wrong, ..Default::default() }
        )
        .is_err()
    );

    let refused = |b: Vec<u8>, what: &str| assert!(matches!(read(&b), Err(Error::Invalid(_))), "{what}");
    // A copy no file names.
    refused(with_manifest(&bytes, |m| m["geometry"]["design"].as_object_mut().unwrap().remove("embedded").map(|_| ()).unwrap()), "orphan");
    // A name that is not listed, or not a geometry part.
    refused(with_manifest(&bytes, |m| m["geometry"]["design"]["embedded"] = json!("geometry/other.solidcraft")), "unlisted");
    for bad in ["geometry/../x", "geometry/", "geometry/.hidden", "model.json", "geometry/a/b", "geometry/sp ace"] {
        refused(with_manifest(&bytes, |m| m["geometry"]["design"]["embedded"] = json!(bad)), bad);
    }
    // A part whose bytes are not the file named.
    refused(with_part(&bytes, "geometry/plate.solidcraft", b"not the design".to_vec()), "other bytes");
    // An embedded part in a file of an older format.
    let old = with_manifest(&bytes, |m| m["format"] = json!("fieldcraft/2"));
    assert!(read(&old).is_err());
}

/// Preferred run settings round trip in the manifest, outside the model part, and are checked.
#[test]
fn run_settings_round_trip_and_are_checked() {
    use fieldcraft_io::{Backend, RunSettings};
    let f = sample();
    let run: fieldcraft_io::Run = [("Flow".to_string(), RunSettings { backend: Backend::Gpu, fallback: Some(Backend::Cpu) })].into_iter().collect();
    let extras = fieldcraft_io::Extras { run: run.clone(), ..Default::default() };
    let bytes = fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &extras).unwrap();
    assert_eq!(read(&bytes).unwrap().run, run);
    let manifest: Value = serde_json::from_slice(&parts(&bytes)[0].1).unwrap();
    assert_eq!(manifest["run"], json!({"Flow": {"backend": "gpu", "fallback": "cpu"}}));
    assert_eq!(parts(&bytes)[1].1, parts(&bytes_of(&f))[1].1, "outside the definition");
    for (what, run) in [
        ("falling back on itself", json!({"Flow": {"backend": "gpu", "fallback": "gpu"}})),
        ("an unknown backend", json!({"Flow": {"backend": "tpu"}})),
        ("a bad step name", json!({"1 x": {"backend": "cpu"}})),
        ("an unknown key", json!({"Flow": {"backend": "cpu", "threads": 4}})),
    ] {
        assert!(read(&with_manifest(&bytes, |m| m["run"] = run.clone())).is_err(), "{what}");
    }
    let bad = fieldcraft_io::Extras {
        run: [("Flow".to_string(), RunSettings { backend: Backend::Cpu, fallback: Some(Backend::Cpu) })].into_iter().collect(),
        ..Default::default()
    };
    assert!(fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &bad).is_err());
}

/// The shapes of the regions' bodies round trip in the manifest, outside the model part, and are
/// checked.
#[test]
fn em_shapes_round_trip_and_are_checked() {
    let f = sample();
    let shape = fieldcraft_model::EmShape {
        bounds: [[-0.1 - 0.2, 0.0, 0.0], [1.0, 2.0, 3.0]],
        volume: 6.6,
        area: 26.0,
        centroid: [0.35, 1.0, 1.5],
        faces: vec![fieldcraft_model::EmFace { centre: [1.0 / 3.0, 0.1 + 0.2, 0.0], area: 2.6, mark: [0.1; 3] }; 6],
        ports: vec![[0.35, 1.0, 0.0]],
    };
    let em_shapes: fieldcraft_io::EmShapes = [("WG".to_string(), Some(shape)), ("Mine".to_string(), None)].into_iter().collect();
    let extras = fieldcraft_io::Extras { em_shapes: em_shapes.clone(), ..Default::default() };
    let bytes = fieldcraft_io::write_with(&f.model, &f.geometry, &f.journal, &f.journal_header, &f.view, &extras).unwrap();
    assert_eq!(read(&bytes).unwrap().em_shapes, em_shapes);
    assert_eq!(parts(&bytes)[1].1, parts(&bytes_of(&f))[1].1, "outside the definition");
    assert!(!String::from_utf8(parts(&bytes_of(&f))[0].1.clone()).unwrap().contains("em_shapes"), "left out when empty");
    type Edit = fn(&mut Value);
    let edits: [(&str, Edit); 4] = [
        ("a bad region name", |m| m["em_shapes"]["1 x"] = Value::Null),
        ("an unknown key", |m| m["em_shapes"]["WG"]["mass"] = json!(1)),
        ("too many ports", |m| m["em_shapes"]["WG"]["ports"] = json!(vec![[0, 0, 0]; fieldcraft_model::MAX_PORTS as usize + 1])),
        ("too many regions", |m| (0..100).for_each(|i| m["em_shapes"][format!("R{i}")] = Value::Null)),
    ];
    for (what, edit) in edits {
        assert!(read(&with_manifest(&bytes, edit)).is_err(), "{what}");
    }
}

/// Frictionless and cylindrical supports and a remote displacement (a reference point, its
/// coupling and a displacement on it) round trip; a cylindrical component left free is not
/// written, and the boundary conditions a file held before them are written as they were, so
/// such files still read.
#[test]
fn supports_and_remote_displacements_round_trip() {
    use fieldcraft_model::{BoundaryCondition, Coupling, CouplingKind, Dofs, ReferencePoint, Target};
    let mut f = sample();
    let m = &mut f.model;
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("all".into()) }).unwrap();
    let before = String::from_utf8(parts(&bytes_of(&f))[1].1.clone()).unwrap();
    assert!(before.contains(r#""type": "fixed""#) && !before.contains("frictionless"), "{before}");
    assert_eq!(read(&bytes_of(&f)).unwrap(), f, "a file without the new supports reads as before");

    let m = &mut f.model;
    m.add_boundary_condition("slide", BoundaryCondition::Frictionless { target: Target::Set("all".into()) }).unwrap();
    let pin = BoundaryCondition::Cylindrical {
        target: Target::Set("all".into()),
        origin: [0.5, 0.5, 0.0],
        axis: [0.0, 0.0, 1.0],
        radial: Some(1e-4),
        axial: None,
        tangential: Some(0.0),
    };
    m.add_boundary_condition("pin", pin).unwrap();
    m.add_reference_point("Remote", ReferencePoint { xyz: [2.0, 0.5, 0.5], label: 0 }).unwrap();
    m.add_coupling("Remote", Coupling { reference_point: "Remote".into(), set: "all".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
        .unwrap();
    let values = [Some(1e-3), None, None, None, None, Some(0.01)];
    m.add_boundary_condition("Remote", BoundaryCondition::Displacement { target: Target::ReferencePoint("Remote".into()), values }).unwrap();
    let bytes = bytes_of(&f);
    let back = read(&bytes).unwrap();
    assert_eq!(back, f);
    assert_eq!(bytes_of(&back), bytes, "the same model gives the same bytes");
    let text = String::from_utf8(parts(&bytes)[1].1.clone()).unwrap();
    assert!(text.contains("frictionless") && text.contains("cylindrical") && text.contains("radial"), "{text}");
    assert!(!text.contains("axial"), "a free component is left out: {text}");
}

/// A harmonic step's result: two frequencies at two nodes and a reference point.
fn harmonic_result() -> fieldcraft_solver::HarmonicResult {
    let frame = |frequency: f64| fieldcraft_solver::HarmonicFrame {
        frequency,
        displacement: vec![[1.0, 2.0, 3.0], [0.5, f64::NAN, -0.0]],
        displacement_imag: vec![[-1.0, 0.0, 0.25], [0.0, 1e-300, 0.0]],
        rotation: Vec::new(),
        rotation_imag: Vec::new(),
        point_motion: vec![[1.0, 0.0, 0.0, 0.0, 0.0, 0.1]],
        point_motion_imag: vec![[0.0, 0.0, 0.0, 0.0, 0.0, -0.1]],
    };
    fieldcraft_solver::HarmonicResult {
        step: "Shake".into(),
        nodes: vec![1, 4],
        reference_points: vec![("RP".into(), 9)],
        frames: vec![frame(10.0), frame(20.0)],
        stats: Default::default(),
        warnings: vec!["a note".into()],
    }
}

/// #881: a harmonic step's result is kind 6, kept bit for bit; an older encoding opens without its
/// results and says so; a newer encoding opens without them and says it is newer; an unknown kind is refused, naming a newer encoding; what
/// reading relies on is checked when writing.
#[test]
fn harmonic_results_round_trip_and_other_encodings_open_without_results() {
    use fieldcraft_io::results::{self, Solved, SolvedRef, StoredRef, legacy::Decoded};
    use fieldcraft_solver::StepResult;
    let want = harmonic_result();
    let result = StepResult::Harmonic(want.clone());
    let f = sample();
    let bytes = with_legacy_results(&f, &[("Shake", StoredRef { definition: [5; 32], result: SolvedRef::Implicit(&result) })]);
    let back = read(&bytes).unwrap();
    assert_eq!(back.results.len(), 1);
    let Solved::Implicit(StepResult::Harmonic(h)) = &back.results[0].result else { panic!("a harmonic result") };
    let bits = |r: &fieldcraft_solver::HarmonicResult| -> Vec<u64> {
        r.frames.iter().flat_map(|f| f.displacement.iter().chain(&f.displacement_imag).flatten().map(|x| x.to_bits()).collect::<Vec<_>>()).collect()
    };
    assert_eq!(bits(h), bits(&want), "every bit kept, NaN and −0 included");
    assert_eq!((h.frames[1].frequency, &h.reference_points, &h.warnings), (20.0, &want.reference_points, &want.warnings));
    let again: Vec<(&str, StoredRef<'_>)> =
        back.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    // Compared as the legacy encoding's bytes: every float bit for bit, NaN payloads and signs included.
    assert_eq!(bits_of(&read(&with_results(&back, &again)).unwrap().results), bits_of(&back.results), "written back packed, the same results");
    let part = parts(&bytes)[4].1.clone();
    assert_eq!(&part[..8], b"MCRSLT16");
    assert_eq!(results::legacy::MAGIC, b"MCRSLT16");
    let kind_at = 12 + 8 + "Shake".len() + 32;
    assert_eq!(part[kind_at], 6, "a harmonic result is kind 6");

    // A newer encoding opens without its results and says it is newer; an older one only that it
    // is another.
    for (magic, newer) in [(b"MCRSLT18", true), (b"MCRSLT13", false)] {
        let mut other = part.clone();
        other[..8].copy_from_slice(magic);
        assert_eq!(results::legacy::decode(&other).unwrap(), Decoded::OtherVersion(String::from_utf8_lossy(magic).into_owned()));
        let file = read(&with_part(&bytes, "results.bin", other)).unwrap();
        let note = file.results_note.unwrap_or_default();
        assert!(file.results.is_empty() && note.contains("solve again"), "{note}");
        assert_eq!(note.contains("a newer encoding"), newer, "{note}");
        assert_eq!(results::legacy::is_newer(&String::from_utf8_lossy(magic)), newer);
    }
    // A kind this encoding does not know is refused, naming a newer encoding.
    let payload = part[kind_at + 9..].to_vec();
    let e = results::legacy::decode(&results_part("Shake", 10, &payload)).unwrap_err().to_string();
    assert!(e.contains("unknown kind 10") && e.contains("newer encoding"), "{e}");
    // Hostile: a part cut anywhere is an error, damaged bytes an error or a result, never a panic.
    let whole = results_part("Shake", 6, &payload);
    for cut in 0..whole.len() {
        assert!(results::legacy::decode(&whole[..cut]).is_err(), "cut at {cut}");
    }
    for at in 0..payload.len() {
        let mut damaged = payload.clone();
        damaged[at] ^= 0xFF;
        let _ = results::legacy::decode(&results_part("Shake", 6, &damaged));
    }

    // What reading relies on is refused when written: per-node arrays of the nodes' length, real
    // and imaginary rotations alike, a point motion per reference point, positive frequencies.
    let mut short = want.clone();
    short.frames[1].displacement_imag.pop();
    assert_encode_refused("Shake", SolvedRef::Implicit(&StepResult::Harmonic(short)), "imaginary displacement has 1 values for 2");
    let mut uneven = want.clone();
    uneven.frames[0].rotation = vec![[0.0; 3]; 2];
    assert_encode_refused("Shake", SolvedRef::Implicit(&StepResult::Harmonic(uneven)), "real and imaginary rotations differ");
    let mut pointless = want.clone();
    pointless.frames[0].point_motion_imag.clear();
    assert_encode_refused("Shake", SolvedRef::Implicit(&StepResult::Harmonic(pointless)), "imaginary point motion has 0 values for 1");
    let mut zero = want.clone();
    zero.frames[0].frequency = 0.0;
    assert_encode_refused("Shake", SolvedRef::Implicit(&StepResult::Harmonic(zero)), "is not a positive number");
    let mut unsorted = want;
    unsorted.nodes = vec![4, 1];
    assert_encode_refused("Shake", SolvedRef::Implicit(&StepResult::Harmonic(unsorted)), "do not ascend");
}

/// 6-DOF modal participation factors, rotational effective mass, centre of mass, and inertia
/// survive `results.bin` encode/decode bit for bit.
#[test]
fn frequency_6dof_participation_round_trips() {
    use fieldcraft_io::results::{self, Solved, SolvedRef, StoredRef, legacy::Decoded};
    use fieldcraft_solver::{FrequencyResult, Mode, Stats, StepResult};
    let freq = FrequencyResult {
        step: "Modes".into(),
        nodes: vec![1, 2],
        reference_points: Vec::new(),
        modes: vec![Mode {
            eigenvalue: 400.0,
            frequency: 20.0 / (2.0 * std::f64::consts::PI),
            shape: vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
            rotation: vec![[0.0; 3]; 2],
            participation: [1.5, 0.25, -0.5],
            effective_mass: [2.25, 0.0625, 0.25],
            point_shape: Vec::new(),
            rotation_participation: [0.1, -0.3, 0.7],
            rotation_effective_mass: [0.01, 0.09, 0.49],
        }],
        total_mass: 3.0,
        stats: Stats { dofs: 6, equations: 3, factor_entries: 6, lanczos_vectors: 3 },
        warnings: Vec::new(),
        total_mass_axis: [3.0, 3.0, 3.0],
        center_of_mass: [0.5, 0.0, 0.0],
        total_inertia: [0.25, 1.0, 1.25],
    };
    let step_res = StepResult::Frequency(freq.clone());
    let encoded = common::legacy::encode(&[("Modes", StoredRef { definition: [7u8; 32], result: SolvedRef::Implicit(&step_res) })]).unwrap();
    let Decoded::Results(items) = results::legacy::decode(&encoded).unwrap() else { panic!("expected Results") };
    assert_eq!(items.len(), 1);
    assert_eq!(items[0].result, Solved::Implicit(StepResult::Frequency(freq)));
}

/// An old file whose results hold values JSON cannot hold re-saves as format 7 with nothing dropped, bit for bit.
#[test]
fn an_old_file_with_non_finite_results_resaves_bit_for_bit() {
    use fieldcraft_io::results::{SolvedRef, StoredRef};
    let [payload, signalling, up, down] = common::ODD;
    let f = sample();
    let mut heat = heat_result();
    (heat.applied_total, heat.reaction_total) = (payload, up);
    heat.loads[0].heat = signalling;
    heat.frames[1][0] = down;
    let result = fieldcraft_solver::StepResult::Heat(heat);
    let six = with_legacy_results(&f, &[("Heat", StoredRef { definition: [5; 32], result: SolvedRef::Implicit(&result) })]);
    let old = read(&six).unwrap();
    assert_eq!(old.results.len(), 1, "the old file opens with its results");
    let refs: Vec<(&str, StoredRef<'_>)> =
        old.results.iter().map(|s| (s.result.step(), StoredRef { definition: s.definition, result: s.result.as_ref() })).collect();
    let back = read(&with_results(&old, &refs)).unwrap();
    assert!(back.results_note.is_none(), "{:?}", back.results_note);
    assert_eq!(bits_of(&back.results), bits_of(&old.results), "re-saved as format 7, the same results");
}

/// Explicit beam rotational fields, beam section forces, and reaction-moment / rotation histories
/// survive format 7 save/read bit for bit, and legacy `MCRSLT14`/`MCRSLT15`/`MCRSLT16` explicit
/// payloads still decode with the new fields defaulted to empty.
#[test]
fn explicit_beam_results_round_trip_and_v14_compat() {
    use fieldcraft_explicit::{BeamForces, BeamFrame, Energies, ExplicitResult, Frame, History};
    use fieldcraft_io::codec;
    use fieldcraft_io::results::legacy::{self, Decoded};
    use fieldcraft_io::results::{Solved, SolvedRef, StoredRef};

    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let explicit = ExplicitResult {
        step: "Flex".into(),
        nodes: vec![1, 2],
        elements: vec![1],
        frames: vec![Frame {
            time: 1.0e-3,
            displacement: vec![[0.0; 3], [1.0e-4, 2.0e-3, 0.0]],
            velocity: vec![[0.0; 3], [0.0, 0.5, 0.0]],
            stress: vec![[1.2e7, 0.0, 0.0, 3.0e5, 0.0, 0.0]],
            strain: vec![[5.0e-5, 0.0, 0.0, 2.0e-6, 0.0, 0.0]],
            plastic_strain: Vec::new(),
            damage: Vec::new(),
            temperature: Vec::new(),
            failed: vec![false],
            rotation: vec![[0.0; 3], [0.01, -0.02, 0.15]],
            angular_velocity: vec![[0.0; 3], [1.5, -2.5, 12.0]],
            beams: vec![BeamFrame {
                label: 1,
                forces: BeamForces { axes: [axes; 2], ends: [[100.0, 10.0, 0.0, 5.0, 0.0, -40.0], [100.0, 10.0, 0.0, 5.0, 0.0, 0.0]] },
            }],
            shells: Vec::new(),
        }],
        history: History {
            time: vec![0.0, 1.0e-3],
            increment: vec![1.0e-6, 1.0e-6],
            energies: vec![Energies::default(), Energies { kinetic: 0.25, internal: 0.75, external: 1.0, ..Energies::default() }],
            momentum: vec![[0.0; 3], [0.0, 0.1, 0.0]],
            constraint_force: vec![[0.0; 3], [0.0, -10.0, 0.0]],
            contact_force: vec![Vec::new(), Vec::new()],
            nodes: vec![2],
            displacement: vec![vec![[0.0; 3]], vec![[1.0e-4, 2.0e-3, 0.0]]],
            velocity: vec![vec![[0.0; 3]], vec![[0.0, 0.5, 0.0]]],
            constraint_moment: vec![[0.0; 3], [-5.0, 0.0, -40.0]],
            rotation: vec![vec![[0.0; 3]], vec![[0.01, -0.02, 0.15]]],
            angular_velocity: vec![vec![[0.0; 3]], vec![[1.5, -2.5, 12.0]]],
        },
        controlling: Vec::new(),
        initial_increment: 1.0e-6,
        increments: 1000,
        time: 1.0e-3,
        completed: true,
        total_mass: 2.5,
        energy: Energies { kinetic: 0.25, internal: 0.75, external: 1.0, ..Energies::default() },
        initial_kinetic: 0.0,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        warnings: Vec::new(),
    };
    let f = sample();
    let bytes = with_results(&f, &[("Flex", StoredRef { definition: [9u8; 32], result: SolvedRef::Explicit(&explicit) })]);
    let back = read(&bytes).unwrap();
    assert!(back.results_note.is_none(), "{:?}", back.results_note);
    assert_eq!(back.results.len(), 1);
    assert_eq!(back.results[0].result, Solved::Explicit(explicit.clone()));

    // Length mismatches on the newly serialized rotational arrays are refused on write.
    let mut bad_rot = explicit.clone();
    bad_rot.frames[0].rotation.pop();
    assert!(fieldcraft_io::rstore::kinds::check_solved(SolvedRef::Explicit(&bad_rot)).is_err());
    let mut bad_hist = explicit.clone();
    bad_hist.history.constraint_moment.pop();
    assert!(fieldcraft_io::rstore::kinds::check_solved(SolvedRef::Explicit(&bad_hist)).is_err());

    // Legacy MCRSLT14..MCRSLT16 explicit payloads (without the 6 newly serialized fields) decode
    // with empty defaults.
    #[derive(serde::Serialize)]
    struct Frame14 {
        time: f64,
        displacement: Vec<[f64; 3]>,
        velocity: Vec<[f64; 3]>,
        stress: Vec<[f64; 6]>,
        strain: Vec<[f64; 6]>,
        plastic_strain: Vec<f64>,
        damage: Vec<f64>,
        temperature: Vec<f64>,
        failed: Vec<bool>,
    }
    #[derive(serde::Serialize)]
    struct History14 {
        time: Vec<f64>,
        increment: Vec<f64>,
        energies: Vec<Energies>,
        momentum: Vec<[f64; 3]>,
        constraint_force: Vec<[f64; 3]>,
        contact_force: Vec<Vec<f64>>,
        nodes: Vec<u32>,
        displacement: Vec<Vec<[f64; 3]>>,
        velocity: Vec<Vec<[f64; 3]>>,
    }
    #[derive(serde::Serialize)]
    struct Explicit14 {
        step: String,
        nodes: Vec<u32>,
        elements: Vec<u32>,
        frames: Vec<Frame14>,
        history: History14,
        controlling: Vec<fieldcraft_explicit::ControllingElement>,
        initial_increment: f64,
        increments: u64,
        time: f64,
        completed: bool,
        total_mass: f64,
        energy: Energies,
        initial_kinetic: f64,
        eroded: Vec<fieldcraft_explicit::ErodedElement>,
        contacts: Vec<fieldcraft_explicit::ContactSummary>,
        mass_scaling: Option<fieldcraft_explicit::MassScalingSummary>,
        warnings: Vec<String>,
    }
    let v14 = Explicit14 {
        step: "Legacy".into(),
        nodes: vec![1, 2],
        elements: vec![1],
        frames: vec![Frame14 {
            time: 0.5e-3,
            displacement: vec![[0.0; 3], [1.0e-4, 0.0, 0.0]],
            velocity: vec![[0.0; 3], [0.2, 0.0, 0.0]],
            stress: vec![[1.0e6, 0.0, 0.0, 0.0, 0.0, 0.0]],
            strain: vec![[1.0e-5, 0.0, 0.0, 0.0, 0.0, 0.0]],
            plastic_strain: Vec::new(),
            damage: Vec::new(),
            temperature: Vec::new(),
            failed: vec![false],
        }],
        history: History14 {
            time: vec![0.0],
            increment: vec![1.0e-6],
            energies: vec![Energies::default()],
            momentum: vec![[0.0; 3]],
            constraint_force: vec![[0.0; 3]],
            contact_force: vec![Vec::new()],
            nodes: vec![2],
            displacement: vec![vec![[0.0; 3]]],
            velocity: vec![vec![[0.0; 3]]],
        },
        controlling: Vec::new(),
        initial_increment: 1.0e-6,
        increments: 500,
        time: 0.5e-3,
        completed: true,
        total_mass: 1.0,
        energy: Energies::default(),
        initial_kinetic: 0.0,
        eroded: Vec::new(),
        contacts: Vec::new(),
        mass_scaling: None,
        warnings: Vec::new(),
    };
    let payload14 = codec::encode(&v14).unwrap();
    for legacy_magic in [b"MCRSLT14", b"MCRSLT15", b"MCRSLT16"] {
        let mut part_legacy = legacy_magic.to_vec();
        part_legacy.extend_from_slice(&1u32.to_le_bytes());
        part_legacy.extend_from_slice(&("Legacy".len() as u64).to_le_bytes());
        part_legacy.extend_from_slice(b"Legacy");
        part_legacy.extend_from_slice(&[3u8; 32]);
        part_legacy.push(3u8);
        part_legacy.extend_from_slice(&(payload14.len() as u64).to_le_bytes());
        part_legacy.extend_from_slice(&payload14);
        let Decoded::Results(legacy_items) = legacy::decode(&part_legacy).unwrap() else { panic!("legacy explicit must decode") };
        let Solved::Explicit(decoded_legacy) = &legacy_items[0].result else { panic!("expected Explicit") };
        assert_eq!(decoded_legacy.step, "Legacy");
        assert_eq!(decoded_legacy.frames[0].displacement[1], [1.0e-4, 0.0, 0.0]);
        assert!(decoded_legacy.frames[0].rotation.is_empty());
        assert!(decoded_legacy.frames[0].angular_velocity.is_empty());
        assert!(decoded_legacy.frames[0].beams.is_empty());
        assert!(decoded_legacy.frames[0].shells.is_empty());
        assert!(decoded_legacy.history.constraint_moment.is_empty());
        assert!(decoded_legacy.history.rotation.is_empty());
        assert!(decoded_legacy.history.angular_velocity.is_empty());
    }
}
