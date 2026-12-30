use fieldcraft_io::roots::Roots;
use fieldcraft_model::units::Preset;
use serde_json::{Value, json};

use super::*;

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fieldcraft-report-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Multi-step benchmark: static cantilever + natural frequency + steady-state heat transfer
/// on the same 10-element hex8 cantilever beam (L = 10 mm, 1 x 1 mm cross-section).
fn multi_step_cantilever() -> Session {
    let mut s = Session::default();
    crate::cmd::solve::tests::cantilever(&mut s);
    // Add thermal conductivity & yield strength to `Mat` so heat transfer + safety factor work.
    s.run_script(&json!([
        {
            "command": "model.material.edit",
            "params": {
                "name": "Mat",
                "elastic": {"type": "isotropic", "young": 1000.0, "poisson": 0.0},
                "density": 1.0,
                "thermal": {"conductivity": 50.0, "specific_heat": 500.0, "expansion": 0.000012, "reference_temperature": 20.0}
            }
        },
        {
            "command": "model.material.strength",
            "params": {"name": "Mat", "yield": 250.0, "ultimate": 400.0}
        },
        {
            "command": "model.boundary_condition.create",
            "params": {"name": "hot_root", "type": "temperature", "target": {"set": "root"}, "value": 100.0}
        },
        {
            "command": "model.boundary_condition.create",
            "params": {"name": "cold_tip", "type": "temperature", "target": {"set": "tip"}, "value": 20.0}
        },
        {
            "command": "model.step.create",
            "params": {
                "name": "SteadyHeat",
                "procedure": {"type": "heat_transfer"},
                "boundary_conditions": ["hot_root", "cold_tip"],
                "loads": []
            }
        },
        {"command": "solve.static", "params": {"step": "Bend"}},
        {"command": "solve.frequency", "params": {"step": "Modes"}},
        {"command": "solve.heat", "params": {"step": "SteadyHeat"}}
    ]))
    .unwrap();
    s
}

fn minimal_png(width: usize, height: usize) -> Vec<u8> {
    let rgba = vec![0x42u8; width * height * 4];
    fieldcraft_render::png(width, height, &rgba).expect("valid PNG")
}

#[test]
fn base64_matches_rfc4648_vectors() {
    assert_eq!(fieldcraft_io::encode_base64(b""), "");
    assert_eq!(fieldcraft_io::encode_base64(b"f"), "Zg==");
    assert_eq!(fieldcraft_io::encode_base64(b"fo"), "Zm8=");
    assert_eq!(fieldcraft_io::encode_base64(b"foo"), "Zm9v");
    assert_eq!(fieldcraft_io::encode_base64(b"foob"), "Zm9vYg==");
    assert_eq!(fieldcraft_io::encode_base64(b"fooba"), "Zm9vYmE=");
    assert_eq!(fieldcraft_io::encode_base64(b"foobar"), "Zm9vYmFy");
    assert_eq!(fieldcraft_io::encode_base64(&PNG_MAGIC), "iVBORw0KGgo=");
}

/// Multi-step benchmark (static cantilever + frequency + steady heat) exported to `.json`,
/// `.md`, and `.html` in both `mm-t-s-N-MPa` and `m-kg-s-N-Pa`, asserting exact agreement with
/// `results.extremes`, `results.reactions`, and `solve.*`, plus read-only session invariance.
#[test]
fn multi_step_benchmark_agrees_with_extremes_reactions_and_solvers_across_unit_systems() {
    let dir = temp_dir("multistep");
    let mut s = multi_step_cantilever();

    for (preset, tag) in [(Preset::MmTonneS, "mm"), (Preset::MKgS, "si")] {
        s.execute("model.units", &json!({"system": preset.label()})).unwrap();

        let rev_before = s.revision();
        let journal_before = s.journal.len();

        // Reference queries from `results.extremes` and `results.reactions` in the same units.
        let vm_ext = s.execute("results.extremes", &json!({"step": "Bend", "field": "von_mises", "top": 3})).unwrap();
        let vm_tip = s.execute("results.extremes", &json!({"step": "Bend", "field": "von_mises", "set": "tip", "top": 3})).unwrap();
        let disp_ext = s.execute("results.extremes", &json!({"step": "Bend", "field": "displacement"})).unwrap();
        let temp_ext = s.execute("results.extremes", &json!({"step": "SteadyHeat", "field": "temperature"})).unwrap();
        let rx_ref = s.execute("results.reactions", &json!({"step": "Bend", "sets": ["root", "tip"]})).unwrap();

        let json_path = dir.join(format!("report-{tag}.json"));
        let md_path = dir.join(format!("report-{tag}.md"));
        let html_path = dir.join(format!("report-{tag}.html"));

        let base_params = |p: &Path| {
            json!({
                "path": p,
                "title": format!("Cantilever Benchmark ({tag})"),
                "sets": ["root", "tip"],
                "top": 3
            })
        };

        let r_json = s.execute("results.report", &base_params(&json_path)).unwrap();
        let r_md = s.execute("results.report", &base_params(&md_path)).unwrap();
        let r_html = s.execute("results.report", &base_params(&html_path)).unwrap();

        // Read-only session command: neither model revision nor journal changes.
        assert_eq!(s.revision(), rev_before);
        assert_eq!(s.journal.len(), journal_before);

        assert_eq!(r_json["format"], "json");
        assert_eq!(r_md["format"], "markdown");
        assert_eq!(r_html["format"], "html");
        assert_eq!(r_json["steps"], json!(["Bend", "Modes", "SteadyHeat"]));
        assert_eq!(r_json["display_units"], preset.label());

        let parsed: Value = serde_json::from_str(&std::fs::read_to_string(&json_path).unwrap()).unwrap();
        assert_eq!(parsed["metadata"]["unit_system"], preset.label());
        assert_eq!(parsed["metadata"]["fieldcraft_version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(parsed["model"]["nodes"], s.model.nodes().len());
        assert_eq!(parsed["model"]["elements"], s.model.elements().len());
        assert_eq!(parsed["model"]["check"]["ready"], true);

        // Step 1: Bend (static)
        let bend = &parsed["steps"][0];
        assert_eq!(bend["name"], "Bend");
        assert_eq!(bend["procedure"], "static");
        let bend_extremes = bend["extremes"].as_array().unwrap();
        let rep_vm = bend_extremes.iter().find(|e| e["field"] == "von_mises" && e.get("set").is_none()).unwrap();
        let rep_vm_tip = bend_extremes.iter().find(|e| e["field"] == "von_mises" && e["set"] == "tip").unwrap();
        let rep_disp = bend_extremes.iter().find(|e| e["field"] == "displacement" && e.get("set").is_none()).unwrap();
        assert_eq!(rep_vm["max"]["node"], vm_ext["max"]["node"]);
        assert_eq!(rep_vm["max"]["value"], vm_ext["max"]["value"]);
        assert_eq!(rep_vm["top_max"].as_array().unwrap().len(), 3);
        assert_eq!(rep_vm["top_max"], vm_ext["top_max"]);
        assert_eq!(rep_vm_tip["max"]["value"], vm_tip["max"]["value"]);
        assert_eq!(rep_disp["max"]["node"], disp_ext["max"]["node"]);
        assert_eq!(rep_disp["max"]["value"], disp_ext["max"]["value"]);
        assert!(
            bend_extremes.iter().any(|e| e["field"] == "safety_factor"),
            "default static fields include safety_factor when yield strength is set"
        );

        // Reaction sums match `results.reactions` exactly and balance in equilibrium.
        let rx = &bend["reactions"];
        assert_eq!(rx["balanced"], true);
        assert_eq!(rx["sets"][0]["set"], "root");
        assert_eq!(rx["sets"][0]["force"], rx_ref["sets"][0]["force"]);
        assert_eq!(rx["sets"][0]["moment"], rx_ref["sets"][0]["moment"]);
        assert_eq!(rx["total"]["force"], rx_ref["total"]["force"]);
        assert_eq!(rx["applied_total"], rx_ref["applied"]);

        // Step 2: Modes (frequency)
        let modes = &parsed["steps"][1];
        assert_eq!(modes["name"], "Modes");
        assert_eq!(modes["procedure"], "frequency");
        let modal_modes = modes["modal"]["modes"].as_array().unwrap();
        let freq_res = match s.result("Modes").unwrap().kind() {
            Kind::Frequency(f) => f,
            _ => panic!("expected frequency result"),
        };
        assert_eq!(modal_modes.len(), freq_res.modes.len());
        assert_eq!(modal_modes[0]["frequency"].as_f64().unwrap(), freq_res.modes[0].frequency);

        // Step 3: SteadyHeat (heat transfer)
        let heat = &parsed["steps"][2];
        assert_eq!(heat["name"], "SteadyHeat");
        assert_eq!(heat["procedure"], "heat_transfer");
        assert_eq!(heat["heat"]["balanced"], true);
        let rep_temp = heat["extremes"].as_array().unwrap().iter().find(|e| e["field"] == "temperature" && e.get("set").is_none()).unwrap();
        assert_eq!(rep_temp["max"]["value"], temp_ext["max"]["value"]);
        assert_eq!(rep_temp["min"]["value"], temp_ext["min"]["value"]);

        // Markdown & HTML contain key headings, unit labels, and step names.
        let md = std::fs::read_to_string(&md_path).unwrap();
        let html = std::fs::read_to_string(&html_path).unwrap();
        assert!(md.contains("# Cantilever Benchmark"));
        assert!(md.contains(preset.label()));
        assert!(md.contains("Step `Bend`"));
        assert!(md.contains("Step `Modes`"));
        assert!(md.contains("Step `SteadyHeat`"));
        assert!(html.starts_with("<!DOCTYPE html>"));
        assert!(html.contains("<style>"));
        assert!(html.contains("Cantilever Benchmark"));
        assert!(html.contains(preset.label()));
        assert!(html.contains("<code>Bend</code>"));
        assert!(html.contains("<code>Modes</code>"));
        assert!(html.contains("<code>SteadyHeat</code>"));
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn repeated_calls_are_byte_for_byte_deterministic() {
    let dir = temp_dir("determinism");
    let mut s = multi_step_cantilever();
    let img = dir.join("shot.png");
    std::fs::write(&img, minimal_png(8, 6)).unwrap();

    for ext in ["json", "md", "html"] {
        let p1 = dir.join(format!("run1.{ext}"));
        let p2 = dir.join(format!("run2.{ext}"));
        let call = |path: &Path| {
            json!({
                "path": path,
                "title": "Determinism Check",
                "sets": ["root"],
                "top": 2,
                "images": [{"path": &img, "caption": "Figure A"}]
            })
        };
        s.execute("results.report", &call(&p1)).unwrap();
        s.execute("results.report", &call(&p2)).unwrap();
        let b1 = std::fs::read(&p1).unwrap();
        let b2 = std::fs::read(&p2).unwrap();
        assert_eq!(b1, b2, "output for .{ext} must be identical byte-for-byte");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn html_xss_and_markdown_table_escaping_are_strict() {
    let dir = temp_dir("xss");
    let mut s = multi_step_cantilever();
    let img = dir.join("fig.png");
    std::fs::write(&img, minimal_png(4, 4)).unwrap();

    let payload = "<script>alert(1)</script> & \"quote\" 'apos' | pipe";
    let html_path = dir.join("xss.html");
    let md_path = dir.join("xss.md");

    s.execute(
        "results.report",
        &json!({
            "path": &html_path,
            "title": payload,
            "images": [{"path": &img, "caption": payload}]
        }),
    )
    .unwrap();
    let html = std::fs::read_to_string(&html_path).unwrap();
    assert!(!html.contains("<script>alert(1)</script>"), "raw script tag must never appear in HTML");
    assert!(html.contains("&lt;script&gt;alert(1)&lt;/script&gt; &amp; &quot;quote&quot; &#39;apos&#39; | pipe"));

    s.execute(
        "results.report",
        &json!({
            "path": &md_path,
            "title": payload,
            "images": [{"path": &img, "caption": payload}]
        }),
    )
    .unwrap();
    let md = std::fs::read_to_string(&md_path).unwrap();
    assert!(!md.contains("<script>"), "raw HTML tags must be escaped in Markdown too");

    // Also test direct rendering with hostile step, set, and material names in ReportData.
    let hostile_name = "<script>alert(1)</script>|line1\nline2\"'&";
    let data = ReportData {
        metadata: ReportMetadata {
            title: hostile_name.to_string(),
            fieldcraft_version: "0.11.0".to_string(),
            unit_system: "mm-t-s-N-MPa".to_string(),
            units: BTreeMap::new(),
            model_revision: 1,
            model_path: Some(hostile_name.to_string()),
            sample: None,
            geometry: GeometryProvenance { design: None, meshes: Vec::new() },
            generation_note: "Deterministic".to_string(),
        },
        model: ModelSummary {
            nodes: 0,
            elements: 0,
            element_counts: Vec::new(),
            bounding_box: None,
            check: ModelCheckSummary {
                ready: false,
                errors: 1,
                warnings: 0,
                diagnostics: vec![DiagnosticEntry {
                    severity: "error".to_string(),
                    subject: hostile_name.to_string(),
                    message: hostile_name.to_string(),
                }],
            },
            materials: vec![MaterialEntry { name: hostile_name.to_string(), summary: hostile_name.to_string() }],
            sections: vec![SectionEntry {
                name: hostile_name.to_string(),
                set: hostile_name.to_string(),
                material: hostile_name.to_string(),
                kind: "solid".to_string(),
                formulation: "full".to_string(),
                details: hostile_name.to_string(),
            }],
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            interactions: Vec::new(),
        },
        steps: vec![StepReport {
            name: hostile_name.to_string(),
            procedure: "static".to_string(),
            procedure_details: hostile_name.to_string(),
            active_boundary_conditions: vec![hostile_name.to_string()],
            active_loads: vec![hostile_name.to_string()],
            solver_stats: SolverStats::default(),
            extremes: Vec::new(),
            reactions: None,
            nonlinear: None,
            modal: None,
            buckling: None,
            heat: None,
            dynamic_energy: None,
            harmonic: None,
            cavity: None,
            magnetostatic: None,
            driven: None,
            fluid: None,
            fluid_fv: None,
            warnings: vec![hostile_name.to_string()],
        }],
        images: Vec::new(),
        warnings: vec![hostile_name.to_string()],
    };
    let rendered_html = render_html(&data, &[]);
    assert!(!rendered_html.contains("<script>"));
    assert!(rendered_html.contains("&lt;script&gt;alert(1)&lt;/script&gt;"));
    let rendered_md = render_markdown(&data);
    assert!(!rendered_md.contains("<script>"));
    assert!(rendered_md.contains("\\|line1 line2"));
    // Verify cell and inline escaping helpers directly.
    assert_eq!(escape_md_cell("a|b\nc<d>e\\f"), "a\\|b c&lt;d&gt;e\\\\f");
    assert_eq!(escape_md_inline(r"\[x\](https://example.invalid/)"), r"\\\[x\\\](https://example.invalid/)");
    assert_eq!(escape_html("&<>\"'"), "&amp;&lt;&gt;&quot;&#39;");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn png_embedding_in_html_and_linking_in_markdown() {
    let dir = temp_dir("png");
    let sub = dir.join("figs");
    std::fs::create_dir_all(&sub).unwrap();
    let mut s = multi_step_cantilever();

    let png_bytes = minimal_png(12, 8);
    let png_path = sub.join("cantilever view.png");
    std::fs::write(&png_path, &png_bytes).unwrap();
    let expected_b64 = fieldcraft_io::encode_base64(&png_bytes);

    let html_path = dir.join("with-img.html");
    let md_path = dir.join("with-img.md");
    let json_path = dir.join("with-img.json");

    let r_html = s
        .execute(
            "results.report",
            &json!({
                "path": &html_path,
                "steps": ["Bend"],
                "images": [
                    &png_path,
                    {"path": &png_path, "caption": "Cantilever von Mises"}
                ]
            }),
        )
        .unwrap();
    assert_eq!(r_html["images"], 2);
    let html = std::fs::read_to_string(&html_path).unwrap();
    assert!(html.contains(&format!("src=\"data:image/png;base64,{expected_b64}\"")));
    assert!(html.contains("<figcaption>Figure 2: Cantilever von Mises</figcaption>"));

    s.execute(
        "results.report",
        &json!({
            "path": &md_path,
            "steps": ["Bend"],
            "images": [{"path": &png_path, "caption": "Cantilever von Mises"}]
        }),
    )
    .unwrap();
    let md = std::fs::read_to_string(&md_path).unwrap();
    assert!(md.contains("![Figure 1: Cantilever von Mises](figs/cantilever%20view.png)"), "{md}");

    s.execute(
        "results.report",
        &json!({
            "path": &json_path,
            "steps": ["Bend"],
            "images": [{"path": &png_path, "caption": "Cantilever von Mises"}]
        }),
    )
    .unwrap();
    let parsed: Value = serde_json::from_str(&std::fs::read_to_string(&json_path).unwrap()).unwrap();
    assert_eq!(parsed["images"][0]["width"], 12);
    assert_eq!(parsed["images"][0]["height"], 8);
    assert_eq!(parsed["images"][0]["bytes"], png_bytes.len());
    assert_eq!(parsed["images"][0]["sha256"], fieldcraft_io::sha256_hex(&png_bytes));

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn security_caps_and_hostile_inputs_are_refused() {
    let dir = temp_dir("security");
    let allowed = dir.join("allowed");
    let outside = dir.join("outside");
    std::fs::create_dir_all(&allowed).unwrap();
    std::fs::create_dir_all(&outside).unwrap();

    let mut s = multi_step_cantilever();

    // 1. Sandbox write-root refusal.
    s.file_access = Roots::new(Some(&allowed), Some(&allowed)).unwrap();
    let outside_report = outside.join("escape.html");
    assert!(s.execute("results.report", &json!({"path": &outside_report})).is_err());
    assert!(!outside_report.exists());

    // Read-root refusal on images outside allowed root.
    let outside_png = outside.join("secret.png");
    std::fs::write(&outside_png, minimal_png(4, 4)).unwrap();
    let inside_report = allowed.join("ok.html");
    assert!(s.execute("results.report", &json!({"path": &inside_report, "images": [&outside_png]})).is_err());
    assert!(!inside_report.exists());

    // 2. Protected file overwrite refusals (.fc, .solidcraft, and SolidCraft JSON content).
    let fc_path = allowed.join("model.fc");
    std::fs::write(&fc_path, b"not-overwritten").unwrap();
    assert!(s.execute("results.report", &json!({"path": &fc_path, "format": "json"})).is_err());
    assert_eq!(std::fs::read(&fc_path).unwrap(), b"not-overwritten");

    let sc_path = allowed.join("design.solidcraft");
    std::fs::write(&sc_path, b"not-overwritten").unwrap();
    assert!(s.execute("results.report", &json!({"path": &sc_path, "format": "json"})).is_err());
    assert_eq!(std::fs::read(&sc_path).unwrap(), b"not-overwritten");

    let disguised_sc = allowed.join("design.json");
    std::fs::write(&disguised_sc, br#"{"format": "solidcraft/1"}"#).unwrap();
    assert!(s.execute("results.report", &json!({"path": &disguised_sc})).is_err());
    assert_eq!(std::fs::read(&disguised_sc).unwrap(), br#"{"format": "solidcraft/1"}"#);

    // 3. Invalid PNG magic header refusal.
    let fake_png = allowed.join("fake.png");
    std::fs::write(&fake_png, b"GIF89a not a png").unwrap();
    let e = s.execute("results.report", &json!({"path": &inside_report, "images": [&fake_png]})).unwrap_err().to_string();
    assert!(e.contains("PNG"), "{e}");

    // 4. Oversized PNG (> MAX_IMAGE_BYTES) refusal without reading full payload.
    let huge_png = allowed.join("huge.png");
    {
        use std::io::Write;
        let mut f = std::fs::File::create(&huge_png).unwrap();
        f.write_all(&PNG_MAGIC).unwrap();
        f.set_len((MAX_IMAGE_BYTES as u64) + 1).unwrap();
    }
    assert!(s.execute("results.report", &json!({"path": &inside_report, "images": [&huge_png]})).is_err());

    // 5. Format unknown / extension mismatch refusals.
    assert!(s.execute("results.report", &json!({"path": allowed.join("out.txt")})).is_err());
    assert!(s.execute("results.report", &json!({"path": allowed.join("out.md"), "format": "html"})).is_err());
    assert!(s.execute("results.report", &json!({"path": allowed.join("out.html"), "format": "pdf"})).is_err());

    // 6. Hostile title, top, fields, sets, image count, unknown image key.
    assert!(s.execute("results.report", &json!({"path": &inside_report, "title": "a\nb"})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "title": "   "})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "title": "x".repeat(MAX_TITLE_BYTES + 1)})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "top": 0})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "top": MAX_REPORT_TOP + 1})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "fields": ["bogus_field"]})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "sets": ["no_such_set"]})).is_err());
    assert!(s.execute("results.report", &json!({"path": &inside_report, "steps": ["Bend", "Bend"]})).is_err());

    let ok_png = allowed.join("ok.png");
    std::fs::write(&ok_png, minimal_png(4, 4)).unwrap();
    let too_many: Vec<Value> = (0..=MAX_REPORT_IMAGES).map(|_| json!(&ok_png)).collect();
    assert!(s.execute("results.report", &json!({"path": &inside_report, "images": too_many})).is_err());
    assert!(
        s.execute("results.report", &json!({"path": &inside_report, "images": [{"path": &ok_png, "extra": 1}]})).is_err(),
        "unknown key in image object must be refused"
    );

    // 7. Stale step handling: explicit stale step refused; implicit omits stale step with warning.
    s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -2]})).unwrap();
    // `Bend` is now stale, while `Modes` and `SteadyHeat` remain current.
    let stale_err = s.execute("results.report", &json!({"path": &inside_report, "steps": ["Bend"]})).unwrap_err().to_string();
    assert!(stale_err.contains("stale"), "{stale_err}");

    let ok_reply = s.execute("results.report", &json!({"path": &inside_report})).unwrap();
    assert_eq!(ok_reply["steps"], json!(["Modes", "SteadyHeat"]));
    let warns = ok_reply["warnings"].as_array().unwrap();
    assert!(warns.iter().any(|w| w.as_str().is_some_and(|t| t.contains("Bend") && t.contains("stale"))), "{ok_reply}");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn refuses_output_overwriting_attached_image_and_truncated_png() {
    let dir = temp_dir("png-safety");
    let mut s = multi_step_cantilever();

    // Extensionless valid PNG must not be overwritten when named as both output and image.
    let extless = dir.join("figure");
    let png_bytes = minimal_png(4, 4);
    std::fs::write(&extless, &png_bytes).unwrap();
    let err = s
        .execute("results.report", &json!({"path": &extless, "format": "markdown", "steps": ["Bend"], "images": [&extless]}))
        .unwrap_err()
        .to_string();
    assert!(err.contains("overwrite"), "{err}");
    assert_eq!(std::fs::read(&extless).unwrap(), png_bytes, "attached image must remain untouched");

    // A file containing only the 8-byte PNG signature must be rejected.
    let truncated = dir.join("truncated.png");
    std::fs::write(&truncated, PNG_MAGIC).unwrap();
    let out = dir.join("out.html");
    let err = s.execute("results.report", &json!({"path": &out, "steps": ["Bend"], "images": [&truncated]})).unwrap_err().to_string();
    assert!(err.contains("PNG"), "{err}");
    assert!(!out.exists());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn relative_markdown_path_normalizes_relative_image_against_cwd() {
    let cwd = std::env::current_dir().unwrap();
    let report = cwd.join("reports").join("report.md");
    assert_eq!(relative_markdown_path(&report, Path::new("fig.png")), "../fig.png");
}

#[test]
fn html_renders_driven_fluid_and_fv_tables() {
    let data = ReportData {
        metadata: ReportMetadata {
            title: "Tables Parity".to_string(),
            fieldcraft_version: "0.11.0".to_string(),
            unit_system: "m-kg-s-N-Pa".to_string(),
            units: BTreeMap::new(),
            model_revision: 1,
            model_path: None,
            sample: None,
            geometry: GeometryProvenance { design: None, meshes: Vec::new() },
            generation_note: "Deterministic".to_string(),
        },
        model: ModelSummary {
            nodes: 0,
            elements: 0,
            element_counts: Vec::new(),
            bounding_box: None,
            check: ModelCheckSummary { ready: true, errors: 0, warnings: 0, diagnostics: Vec::new() },
            materials: Vec::new(),
            sections: Vec::new(),
            boundary_conditions: Vec::new(),
            loads: Vec::new(),
            interactions: Vec::new(),
        },
        steps: vec![StepReport {
            name: "Multi".to_string(),
            procedure: "fluid".to_string(),
            procedure_details: "parity check".to_string(),
            active_boundary_conditions: Vec::new(),
            active_loads: Vec::new(),
            solver_stats: SolverStats::default(),
            extremes: Vec::new(),
            reactions: None,
            nonlinear: None,
            modal: None,
            buckling: None,
            heat: None,
            dynamic_energy: None,
            harmonic: None,
            cavity: None,
            magnetostatic: None,
            driven: Some(DrivenSummary {
                frequency_unit: "GHz".to_string(),
                length_unit: "mm".to_string(),
                order: 2,
                ports: vec![DrivenPortEntry { port: 1, mode: "TE10".to_string(), width: 22.86, height: 10.16, cutoff: 6.56, next_cutoff: 13.1 }],
                frequency_points: 11,
                min_frequency: None,
                max_frequency: None,
                has_far_field: true,
            }),
            fluid: Some(FluidLbmSummary {
                cells: 100,
                fluid_cells: 80,
                steps: 500,
                time_step: 1e-4,
                end_time: 0.05,
                velocity_scale: 1.0,
                mach: 0.05,
                backend: "cpu".to_string(),
                frames: 1,
                time_unit: "s".to_string(),
                velocity_unit: "m/s".to_string(),
                temperature_unit: "C".to_string(),
                steady_reason: Some("converged".to_string()),
                ports: None,
                components: vec![FluidComponentEntry {
                    body: "Chip".to_string(),
                    peak_temperature: Some(112.5),
                    limit: Some(100.0),
                    margin: Some(-12.5),
                    ok: Some(false),
                }],
            }),
            fluid_fv: Some(FluidFvSummary {
                cells: 200,
                steps: 1000,
                time_step: 1e-3,
                end_time: None,
                mach: 0.2,
                backend: "cpu".to_string(),
                stop_reason: "residual".to_string(),
                frames: 1,
                time_unit: "s".to_string(),
                force_unit: "N".to_string(),
                moment_unit: "N*m".to_string(),
                groups: vec![FluidFvGroupEntry {
                    name: "Wing".to_string(),
                    final_force: [1.5, 0.0, 9.0],
                    final_moment: [0.0, 2.25, 0.0],
                    c_d: Some(0.12),
                    c_l: Some(0.75),
                }],
            }),
            warnings: Vec::new(),
        }],
        images: Vec::new(),
        warnings: Vec::new(),
    };
    let html = render_html(&data, &[]);
    assert!(html.contains("TE10") && html.contains("6.56") && html.contains("13.1"), "driven port table missing in HTML");
    assert!(
        html.contains("converged") && html.contains("Chip") && html.contains("112.5") && html.contains("over limit"),
        "fluid table missing in HTML"
    );
    assert!(html.contains("Wing") && html.contains("0.12") && html.contains("0.75") && html.contains("2.25"), "fv wall-group table missing in HTML");
}

#[test]
fn equilibrium_is_unavailable_for_grounded_spring_models() {
    let mut s = Session::default();
    crate::cmd::solve::tests::cantilever(&mut s);
    s.run_script(&json!([
        {"command": "model.spring.create", "params": {"name": "k_ground", "type": "spring", "first": {"set": "tip"}, "direction": {"dof": 3}, "stiffness": 100.0}},
        {"command": "solve.static", "params": {"step": "Bend"}}
    ]))
    .unwrap();
    let dir = temp_dir("spring-eq");
    let json_path = dir.join("report.json");
    s.execute("results.report", &json!({"path": &json_path, "steps": ["Bend"]})).unwrap();
    let parsed: Value = serde_json::from_str(&std::fs::read_to_string(&json_path).unwrap()).unwrap();
    let rx = &parsed["steps"][0]["reactions"];
    assert!(rx.get("balanced").is_none(), "grounded-spring model must not claim Cartesian equilibrium: {rx}");
    assert!(rx["note"].as_str().is_some_and(|n| n.contains("grounded springs")), "{rx}");
    let _ = std::fs::remove_dir_all(&dir);
}
