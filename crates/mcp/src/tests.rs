//! The protocol and the tools driven through JSON-RPC lines, as a client sends them, with
//! hostile input: malformed messages, huge parameters, paths outside the roots, unknown tools.

use std::path::{Path, PathBuf};

use fieldcraft_io::roots::Roots;
use serde_json::{Value, json};

use crate::{Backend, Headless, MAX_LINE, Options, Server};

fn server() -> Server {
    Server::new(Box::new(Headless::default()))
}

fn confined(read: &Path, write: &Path) -> Server {
    Server::new(Box::new(Headless::new(Roots::new(Some(read), Some(write)).unwrap())))
}

fn send(s: &mut Server, msg: Value) -> Value {
    serde_json::from_str(&s.handle_line(&msg.to_string()).unwrap()).unwrap()
}

/// A tool call: (text of the first content block, is_error).
fn call(s: &mut Server, name: &str, args: Value) -> (String, bool) {
    let r = send(s, json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}}));
    let result = &r["result"];
    assert!(result.is_object(), "{name}: {r}");
    let text = result["content"].as_array().unwrap().iter().find(|c| c["type"] == "text").map(|c| c["text"].as_str().unwrap().to_string());
    (text.unwrap_or_default(), result["isError"] == json!(true))
}

fn ok(s: &mut Server, name: &str, args: Value) -> Value {
    let (text, err) = call(s, name, args.clone());
    assert!(!err, "{name} {args}: {text}");
    serde_json::from_str(&text).unwrap_or(Value::String(text))
}

struct Dir(PathBuf);
impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("fieldcraft-mcp-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Dir(std::fs::canonicalize(&d).unwrap())
    }
}
impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn open_routes_step_and_iges_to_the_design_command() {
    let d = Dir::new("exchange");
    let mut s = confined(&d.0, &d.0);
    let step = fieldcraft_geometry::sample::step_assembly(10.0).unwrap();
    let iges = fieldcraft_geometry::sample::iges_block().unwrap();
    for (file, bytes, count) in [("pair.StEp", &step, 2), ("pair.STP", &step, 2), ("pad.iGeS", &iges, 1), ("pad.IGS", &iges, 1)] {
        let path = d.0.join(file);
        std::fs::write(&path, bytes).unwrap();
        let r = ok(&mut s, "open", json!({"path":path,"model":"new"}));
        assert_eq!(r["command"], "geometry.open");
        assert_eq!(r["result"]["model"], "new");
        assert_eq!(r["result"]["bodies"].as_array().unwrap().len(), count);
    }
}

#[test]
fn initialize_lists_tools_and_resources() {
    let mut s = server();
    let r = send(&mut s, json!({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26", "capabilities": {}}}));
    assert_eq!(r["result"]["protocolVersion"], "2025-03-26");
    assert_eq!(r["result"]["serverInfo"]["name"], "fieldcraft");
    assert!(r["result"]["instructions"].as_str().unwrap().contains("headless"));
    let r = send(&mut s, json!({"jsonrpc": "2.0", "id": 2, "method": "initialize", "params": {"protocolVersion": "1999-01-01"}}));
    assert_eq!(r["result"]["protocolVersion"], crate::PROTOCOL_VERSION);
    assert!(s.handle_line(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#).is_none());
    assert!(s.is_initialized());
    let tools = send(&mut s, json!({"jsonrpc": "2.0", "id": 3, "method": "tools/list"}));
    let names: Vec<&str> = tools["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
    for t in [
        "list_commands",
        "execute",
        "batch",
        "inspect_model",
        "check_model",
        "open",
        "save",
        "write_deck",
        "mesh",
        "solve",
        "show_results",
        "probe",
        "reactions",
        "screenshot",
        "select",
        "selection",
        "undo",
        "redo",
    ] {
        assert!(names.contains(&t), "{t}");
    }
    let r = send(&mut s, json!({"jsonrpc": "2.0", "id": 4, "method": "resources/read", "params": {"uri": "fieldcraft://model"}}));
    assert!(r["result"]["contents"][0]["text"].as_str().unwrap().contains("nodes"));
    let r = send(&mut s, json!({"jsonrpc": "2.0", "id": 5, "method": "resources/read", "params": {"uri": "fieldcraft://commands"}}));
    assert!(r["result"]["contents"][0]["text"].as_str().unwrap().contains("solve.static"));
    assert_eq!(send(&mut s, json!({"jsonrpc": "2.0", "id": 6, "method": "ping"}))["result"], json!({}));
}

#[test]
fn malformed_messages_get_json_rpc_errors() {
    let mut s = server();
    let code = |s: &mut Server, line: &str| -> i64 {
        let r: Value = serde_json::from_str(&s.handle_line(line).unwrap()).unwrap();
        r["error"]["code"].as_i64().unwrap()
    };
    assert_eq!(code(&mut s, "{not json"), -32700);
    assert_eq!(code(&mut s, "\"just a string\""), -32600);
    assert_eq!(code(&mut s, "42"), -32600);
    assert_eq!(code(&mut s, "[]"), -32600);
    assert_eq!(code(&mut s, &format!("[{}]", vec!["{}"; 1000].join(","))), -32600);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1}"#), -32600);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":{"a":1},"method":"ping"}"#), -32600);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"nope"}"#), -32601);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{}}"#), -32602);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"rm_rf"}}"#), -32602);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"execute","arguments":[]}}"#), -32602);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"execute","arguments":{}}}"#), -32602);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"execute","arguments":{"command":7}}}"#), -32602);
    assert_eq!(
        code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"execute","arguments":{"command":"x","extra":1}}}"#),
        -32602
    );
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"mesh","arguments":{"method":"voodoo"}}}"#), -32602);
    assert_eq!(code(&mut s, r#"{"jsonrpc":"2.0","id":1,"method":"resources/read","params":{"uri":"file:///etc/passwd"}}"#), -32002);
    // Deeply nested JSON is refused by the parser, not by a stack overflow.
    assert_eq!(code(&mut s, &format!("{}{}", "[".repeat(100_000), "]".repeat(100_000))), -32700);
    // Notifications and responses get no reply; a batch replies to its requests only.
    assert!(s.handle_line(r#"{"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":1}}"#).is_none());
    assert!(s.handle_line(r#"{"jsonrpc":"2.0","id":9,"result":{}}"#).is_none());
    let r: Value =
        serde_json::from_str(&s.handle_line(r#"[{"jsonrpc":"2.0","id":1,"method":"ping"},{"jsonrpc":"2.0","method":"x"}]"#).unwrap()).unwrap();
    assert_eq!(r.as_array().unwrap().len(), 1);
}

#[test]
fn serve_survives_huge_lines_and_bad_bytes() {
    let mut s = server();
    let mut input = Vec::new();
    input.extend(br#"{"jsonrpc":"2.0","id":1,"method":"ping"}"#);
    input.push(b'\n');
    input.extend(br#"{"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"execute","arguments":{"command":"model.info","params":{"x":""#);
    input.extend(vec![b'a'; MAX_LINE + 10]);
    input.extend(b"\"}}}}\n");
    input.extend([0xff, 0xfe, b'\n']);
    input.extend(br#"{"jsonrpc":"2.0","id":3,"method":"ping"}"#);
    input.push(b'\n');
    let mut out = Vec::new();
    s.serve(input.as_slice(), &mut out).unwrap();
    let replies: Vec<Value> = String::from_utf8(out).unwrap().lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    assert_eq!(replies.len(), 4, "{replies:?}");
    assert_eq!(replies[0]["id"], 1);
    assert!(replies[1]["error"]["message"].as_str().unwrap().contains("too large"));
    assert_eq!(replies[2]["error"]["code"], -32700);
    assert_eq!(replies[3]["id"], 3, "the server keeps serving");
}

#[test]
fn hostile_tool_arguments_are_tool_errors() {
    let mut s = server();
    let huge = "x".repeat(1 << 20);
    for (tool, args) in [
        ("execute", json!({"command": "nope.nothing"})),
        ("execute", json!({"command": huge})),
        ("execute", json!({"command": "mesh.node.add", "params": {"label": -1, "xyz": [1e308, null, "a"]}})),
        ("execute", json!({"command": "mesh.element.add", "params": {"label": 1, "kind": "hex20", "nodes": vec![u32::MAX; 20]}})),
        ("execute", json!({"command": "file.open", "params": {"path": "\u{0}"}})),
        ("open", json!({"path": "/etc/passwd"})),
        ("open", json!({"path": "/no/such/model.fieldcraft"})),
        ("open", json!({"path": huge.clone() + ".solidcraft"})),
        ("open", json!({"path": "/no/such/model.fieldcraft", "model": "new"})),
        ("save", json!({})),
        ("write_deck", json!({"format": "abaqus", "path": "/no/such/dir/x.inp"})),
        ("mesh", json!({"method": "tet", "params": {"body": "Nope", "tolerance": 0.5}})),
        ("mesh", json!({"method": "tet", "params": {"surface": 1e300}})),
        ("solve", json!({"analysis": "static"})),
        ("solve", json!({"analysis": "frequency", "step": "Nope", "options": {"max_dofs": -1}})),
        ("show_results", json!({})),
        ("show_results", json!({"bands": 5})),
        ("show_results", json!({"field": "von_mises"})),
        ("probe", json!({"nodes": [1, 2, 3]})),
        ("reactions", json!({"sets": ["nope"], "about": [1e308, 0, 0]})),
        ("screenshot", json!({"view": "iso", "path": "/no/such/dir/x.png"})),
        ("screenshot", json!({"camera": {"yaw": "left", "pitch": 0}})),
        ("screenshot", json!({"camera": {"yaw": 0}})),
        ("screenshot", json!({"camera": {"yaw": 0, "pitch": 0, "distance": -1}})),
        ("screenshot", json!({"camera": {"yaw": 0, "pitch": 0, "distance": 0}})),
        ("screenshot", json!({"camera": {"yaw": 0, "pitch": 0, "zoom": 2}})),
        ("screenshot", json!({"camera": {"yaw": 0, "pitch": 0}, "view": "top"})),
        ("batch", json!({"commands": [{"command": "model.info"}, {"params": {}}, {"command": "model.info"}]})),
        ("batch", json!({"commands": vec![json!({"command": "model.info"}); crate::tools::MAX_STEPS + 1]})),
        ("select", json!({"filter": "faces"})),
        ("select", json!({})),
        ("selection", json!({})),
        ("undo", json!({})),
        ("redo", json!({})),
    ] {
        let (text, err) = call(&mut s, tool, args.clone());
        assert!(err, "{tool} should fail: {text}");
        assert!(text.len() < 100_000, "{tool}: errors stay short");
    }
    // Nothing changed on the way.
    assert_eq!(ok(&mut s, "inspect_model", json!({}))["model"]["nodes"], 0);
    // A huge but valid image size is clamped, not refused or allocated.
    let r = send(
        &mut s,
        json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "screenshot", "arguments": {"width": u64::MAX, "height": 16, "source": "model"}}}),
    );
    assert_eq!(r["result"]["content"][0]["type"], "image", "{r}");
}

/// `screenshot {camera}` turns a headless picture to any orientation: hostile angles are clamped,
/// and the orientation is kept for the next picture.
#[test]
fn screenshot_takes_a_camera_orientation() {
    let mut s = server();
    ok(&mut s, "execute", json!({"command": "file.sample", "params": {"name": "cantilever"}}));
    let picture = |s: &mut Server, args: Value| {
        let r = send(s, json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "screenshot", "arguments": args}}));
        let content = r["result"]["content"].as_array().cloned().unwrap_or_default();
        let info: Value = serde_json::from_str(content[1]["text"].as_str().unwrap()).unwrap();
        (content[0]["data"].as_str().unwrap().to_string(), info)
    };
    let (iso, _) = picture(&mut s, json!({"view": "iso", "width": 64, "height": 48}));
    let (turned, info) = picture(&mut s, json!({"camera": {"yaw": 30, "pitch": 1e9, "distance": 1e300}, "width": 64, "height": 48}));
    assert_ne!(iso, turned);
    assert_eq!(info["view"], json!({"yaw": 30.0, "pitch": 90.0, "distance": 1e9, "target": {"center_of": "mass"}}), "{info}");
    // The reply names what drew it: the viewport's pipeline on a GPU, or the CPU rasterizer.
    assert!(matches!(info["renderer"]["kind"].as_str(), Some("hardware" | "software" | "cpu")), "{info}");
    if fieldcraft_gpu::select::gpu_required() {
        assert!(matches!(info["renderer"]["kind"].as_str(), Some("hardware" | "software")), "FIELDCRAFT_REQUIRE_GPU=1: {info}");
    }
    let (again, _) = picture(&mut s, json!({"width": 64, "height": 48}));
    assert_eq!(again, turned);
    // Aimed at a point, the camera looks at it; a section cuts the mesh.
    let (_, info) =
        picture(&mut s, json!({"camera": {"yaw": 0, "pitch": 0, "target": [1, 2, 3], "fit": true, "fov": 30}, "width": 64, "height": 48}));
    assert_eq!(info["camera"]["target"], json!({"x": 1.0, "y": 2.0, "z": 3.0}), "{info}");
    assert!((info["camera"]["fov"].as_f64().unwrap() - 30f64.to_radians()).abs() < 1e-12, "{info}");
    let (whole, _) = picture(&mut s, json!({"width": 64, "height": 48}));
    let (cut, _) = picture(&mut s, json!({"section": "y", "width": 64, "height": 48}));
    assert_ne!(whole, cut);
    for bad in [json!({"section": "w"}), json!({"camera": {"yaw": 0, "pitch": 0, "target": {"center_of": "mass", "bodies": ["Nope"]}}})] {
        let (text, err) = call(&mut s, "screenshot", bad.clone());
        assert!(err, "{bad}: {text}");
    }
}

fn decode_b64(s: &str) -> Vec<u8> {
    let val = |c: u8| match c {
        b'A'..=b'Z' => c - b'A',
        b'a'..=b'z' => c - b'a' + 26,
        b'0'..=b'9' => c - b'0' + 52,
        b'+' => 62,
        _ => 63,
    };
    let bytes: Vec<u8> = s.bytes().filter(|c| *c != b'=').collect();
    let mut out = Vec::new();
    for chunk in bytes.chunks(4) {
        let n = chunk.iter().enumerate().fold(0u32, |acc, (i, c)| acc | (u32::from(val(*c)) << (18 - 6 * i)));
        out.extend(n.to_be_bytes().into_iter().skip(1).take(chunk.len() - 1));
    }
    out
}

fn png_dims(png: &[u8]) -> (u32, u32) {
    assert!(png.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
    (u32::from_be_bytes([png[16], png[17], png[18], png[19]]), u32::from_be_bytes([png[20], png[21], png[22], png[23]]))
}

/// `screenshot` supports `style` and `legend` (headless only): without options, pictures stay
/// byte-identical; `style` does not persist across calls; invalid options are schema errors.
#[test]
fn screenshot_supports_style_and_legend_options() {
    let mut s = server();
    ok(&mut s, "execute", json!({"command": "file.sample", "params": {"name": "cantilever"}}));
    let shot = |s: &mut Server, args: Value| -> (Vec<u8>, Value) {
        let r = send(s, json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "screenshot", "arguments": args}}));
        assert!(r["result"]["isError"] != json!(true), "{args}: {r}");
        let content = r["result"]["content"].as_array().unwrap();
        let png = decode_b64(content[0]["data"].as_str().unwrap());
        let info: Value = serde_json::from_str(content[1]["text"].as_str().unwrap()).unwrap();
        (png, info)
    };
    let (plain, info_plain) = shot(&mut s, json!({"view": "iso", "width": 160, "height": 100}));
    let (explicit, _) = shot(&mut s, json!({"width": 160, "height": 100, "style": "shaded_edges", "legend": false}));
    assert_eq!(plain, explicit, "default options must match omitting them byte-for-byte");
    assert_eq!((info_plain["width"].as_u64(), info_plain["height"].as_u64()), (Some(160), Some(100)));
    assert_eq!(png_dims(&plain), (160, 100));
    #[cfg(not(target_arch = "wasm32"))]
    {
        let mut h = Headless::default();
        h.execute("file.sample", json!({"name": "cantilever"})).unwrap();
        let f = fieldcraft_engine::view::frame(
            &h.session,
            &fieldcraft_render::Orientation::of(fieldcraft_render::StandardView::Iso),
            160,
            100,
            &fieldcraft_engine::view::Palette::LIGHT,
            None,
        );
        let policy = fieldcraft_gpu::select::Policy::from_env().unwrap();
        let (unchanged, _) =
            fieldcraft_gpu::capture::png(fieldcraft_gpu::capture::shared(), policy, &f.scene, &[&f.symbols], &f.cam, 160, 100).unwrap();
        assert_eq!(plain, unchanged, "omitted options must match the unchanged capture::png path byte-for-byte");
    }

    // Before solving there is no contour, so `legend: true` adds no bar.
    let (unsolved_legend, info_ul) = shot(&mut s, json!({"width": 160, "height": 100, "legend": true}));
    assert_eq!(unsolved_legend, plain);
    assert_eq!(info_ul["height"], 100);

    let (shaded, _) = shot(&mut s, json!({"width": 160, "height": 100, "style": "shaded"}));
    let (wire, _) = shot(&mut s, json!({"width": 160, "height": 100, "style": "wireframe"}));
    assert_ne!(shaded, plain);
    assert_ne!(wire, shaded);
    // `style` is per-screenshot and leaves the session's style intact.
    let (after, _) = shot(&mut s, json!({"width": 160, "height": 100}));
    assert_eq!(after, plain);

    // Solve and show contours: `legend: true` grows the image height by the caption bar's height.
    ok(&mut s, "solve", json!({"analysis": "static", "step": "Load"}));
    ok(&mut s, "show_results", json!({"step": "Load", "field": "von_mises"}));
    let (solved_plain, _) = shot(&mut s, json!({"width": 160, "height": 100}));
    let (with_legend, info_legend) = shot(&mut s, json!({"width": 160, "height": 100, "style": "shaded", "legend": true}));
    let expected_h = 100 + fieldcraft_render::caption::height(100) as u32;
    assert_eq!(png_dims(&with_legend), (160, expected_h));
    assert_eq!(info_legend["height"], u64::from(expected_h));
    assert_ne!(solved_plain, with_legend);

    // Aimed camera (`frame_at_styled`) and minimum image dimensions (16x16) with legend work cleanly.
    let (cam_legend, info_cam) =
        shot(&mut s, json!({"camera": {"yaw": -45, "pitch": 25}, "width": 16, "height": 16, "style": "shaded", "legend": true}));
    let min_h = 16 + fieldcraft_render::caption::height(16) as u32;
    assert_eq!(png_dims(&cam_legend), (16, min_h));
    assert_eq!(info_cam["height"], u64::from(min_h));

    // Session `view.style` is not mutated by per-screenshot `style`.
    ok(&mut s, "execute", json!({"command": "view.style", "params": {"style": "shaded"}}));
    let (session_shaded, _) = shot(&mut s, json!({"view": "iso", "width": 160, "height": 100}));
    let _ = shot(&mut s, json!({"width": 160, "height": 100, "style": "wireframe"}));
    let (still_shaded, _) = shot(&mut s, json!({"width": 160, "height": 100}));
    assert_eq!(still_shaded, session_shaded);

    // Wireframe draws no contour bands, so `legend: true` adds no bar.
    let (wire_legend, info_wl) = shot(&mut s, json!({"width": 160, "height": 100, "style": "wireframe", "legend": true}));
    assert_eq!(png_dims(&wire_legend), (160, 100));
    assert_eq!(info_wl["height"], 100);

    // Hostile/invalid `style` and `legend` values are rejected by schema validation (-32602).
    for bad in [json!({"style": "glossy"}), json!({"style": 7}), json!({"legend": "yes"}), json!({"legend": 1})] {
        let req = json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "screenshot", "arguments": bad.clone()}});
        let r = send(&mut s, req);
        assert_eq!(r["error"]["code"], -32602, "{bad}: {r}");
    }
}

/// `view.save` keeps the camera of the last picture; `view.restore` aims the next one with it.
#[test]
fn a_saved_view_keeps_and_restores_the_picture_camera() {
    let mut s = server();
    ok(&mut s, "execute", json!({"command": "file.sample", "params": {"name": "cantilever"}}));
    // The camera a picture was drawn with (radians).
    let picture = |s: &mut Server, args: Value| {
        let r = send(s, json!({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "screenshot", "arguments": args}}));
        let content = r["result"]["content"].as_array().cloned().unwrap_or_default();
        let info: Value = serde_json::from_str(content[1]["text"].as_str().unwrap()).unwrap();
        (info["camera"]["yaw"].as_f64().unwrap(), info["camera"]["pitch"].as_f64().unwrap())
    };
    let turned = picture(&mut s, json!({"camera": {"yaw": 30, "pitch": 20}, "width": 64, "height": 48}));
    let saved = ok(&mut s, "execute", json!({"command": "view.save", "params": {"name": "Side"}}));
    assert!((saved["view"]["camera"]["yaw"].as_f64().unwrap() - 30.0).abs() < 1e-9, "{saved}");
    let iso = picture(&mut s, json!({"view": "iso", "width": 64, "height": 48}));
    assert!((iso.0 - turned.0).abs() > 0.1);
    ok(&mut s, "execute", json!({"command": "view.restore", "params": {"name": "Side"}}));
    let back = picture(&mut s, json!({"width": 64, "height": 48}));
    assert!((back.0 - turned.0).abs() < 1e-9 && (back.1 - turned.1).abs() < 1e-9, "{back:?} {turned:?}");
}

/// `probe {at}` reads a structural result at the nodes nearest to points (#105); hostile points
/// are refused without a panic.
#[test]
fn probe_takes_points_at() {
    let mut s = server();
    ok(&mut s, "execute", json!({"command": "file.sample", "params": {"name": "cantilever"}}));
    ok(&mut s, "solve", json!({"analysis": "static", "step": "Load"}));
    let r = ok(&mut s, "probe", json!({"step": "Load", "at": [[0, 0, 0]]}));
    let node = &r["nodes"][0];
    assert!(node["xyz"].is_array() && node["distance"].is_number(), "{r}");
    for at in [json!([[1e308, "x"]]), json!(vec![json!([0, 0, 0]); 20_000])] {
        let (text, err) = call(&mut s, "probe", json!({"step": "Load", "at": at}));
        assert!(err && text.len() < 100_000, "{text}");
    }
}

#[test]
fn a_batch_stops_at_the_first_error() {
    let mut s = server();
    let r = call(
        &mut s,
        "batch",
        json!({"commands": [
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 0, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [0, 0, 0]}},
        ]}),
    );
    assert!(r.1);
    let v: Value = serde_json::from_str(&r.0).unwrap();
    assert_eq!((v["completed"].clone(), v["failed"]["index"].clone()), (json!(1), json!(1)));
    assert_eq!(ok(&mut s, "inspect_model", json!({}))["model"]["nodes"], 1);
    ok(&mut s, "undo", json!({}));
    assert_eq!(ok(&mut s, "inspect_model", json!({}))["model"]["nodes"], 0);
    let listed = ok(&mut s, "list_commands", json!({"filter": "SOLVE."}));
    assert!(listed.as_array().unwrap().iter().all(|c| c["id"].as_str().unwrap().starts_with("solve.")));
    // Each command's parameters as JSON Schema, for agents to build valid calls.
    let statics = listed.as_array().unwrap().iter().find(|c| c["id"] == "solve.static").unwrap();
    assert_eq!(statics["schema"]["properties"]["threads"]["maximum"], 256);
}

#[test]
fn file_access_stays_inside_the_roots() {
    let d = Dir::new("roots");
    let (input, output, outside) = (d.0.join("in"), d.0.join("out"), d.0.join("outside"));
    for f in [&input, &output, &outside] {
        std::fs::create_dir_all(f).unwrap();
    }
    let design = fieldcraft_testkit::corpus::Analytic::Cylinder { radius: 5.0, height: 10.0 }.design().unwrap();
    std::fs::write(outside.join("c.solidcraft"), &design).unwrap();
    std::fs::write(input.join("c.solidcraft"), &design).unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink(outside.join("c.solidcraft"), input.join("link.solidcraft")).unwrap();
    let mut s = confined(&input, &output);
    let refused = |s: &mut Server, tool: &str, args: Value| {
        let (text, err) = call(s, tool, args.clone());
        assert!(err && text.contains("automation"), "{tool} {args}: {text}");
    };
    refused(&mut s, "open", json!({"path": outside.join("c.solidcraft")}));
    #[cfg(unix)]
    refused(&mut s, "open", json!({"path": input.join("link.solidcraft")}));
    refused(&mut s, "execute", json!({"command": "geometry.open", "params": {"path": input.join("../outside/c.solidcraft")}}));
    ok(&mut s, "open", json!({"path": input.join("c.solidcraft")}));
    ok(&mut s, "open", json!({"path": input.join("c.solidcraft"), "model": "new"}));
    refused(&mut s, "save", json!({"path": outside.join("m.fieldcraft")}));
    refused(&mut s, "save", json!({"path": input.join("m.fieldcraft")}));
    refused(&mut s, "execute", json!({"command": "file.save_as", "params": {"path": outside.join("m.fieldcraft")}}));
    // A model with all a deck needs, so write_deck reaches its path.
    ok(&mut s, "execute", json!({"command": "file.sample", "params": {"name": "cantilever"}}));
    refused(&mut s, "write_deck", json!({"format": "abaqus", "path": outside.join("m.inp")}));
    refused(&mut s, "screenshot", json!({"path": outside.join("x.png")}));
    refused(&mut s, "screenshot", json!({"path": input.join("x.png")}));
    refused(&mut s, "execute", json!({"command": "file.recovery.list", "params": {"dir": outside}}));
    ok(&mut s, "save", json!({"path": output.join("m.fieldcraft")}));
    ok(&mut s, "screenshot", json!({"path": output.join("x.png")}));
    assert!(output.join("m.fieldcraft").is_file() && output.join("x.png").is_file());
    assert_eq!(std::fs::read_dir(&outside).unwrap().count(), 1, "nothing written outside");
}

#[test]
fn roots_imply_headless() {
    let d = Dir::new("connect");
    let options = Options { connect: Some("127.0.0.1:1".into()), roots: Roots::new(Some(&d.0), None).unwrap(), ..Options::default() };
    assert!(crate::backend(options).err().unwrap().contains("cannot be combined"));
    // An app that cannot be reached: headless, with a note.
    let (b, note) = crate::backend(Options { connect: Some("127.0.0.1:1".into()), ..Options::default() }).unwrap();
    assert!(note.unwrap().contains("running headless"));
    assert!(b.describe().contains("headless"));
}

#[test]
fn base64_matches_the_rfc_vectors() {
    use crate::tools::base64;
    for (i, o) in [("", ""), ("f", "Zg=="), ("fo", "Zm8="), ("foo", "Zm9v"), ("foob", "Zm9vYg=="), ("fooba", "Zm9vYmE="), ("foobar", "Zm9vYmFy")] {
        assert_eq!(base64(i.as_bytes()), o);
    }
}

#[test]
fn every_bundled_skill_is_discoverable_and_returns_its_exact_source() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../skills");
    let mut sources: Vec<_> =
        std::fs::read_dir(root).unwrap().map(|entry| entry.unwrap().path()).filter(|path| path.join("SKILL.md").is_file()).collect();
    sources.sort();
    for version in crate::SUPPORTED_VERSIONS {
        let mut s = server();
        let init = send(&mut s, json!({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": version}}));
        assert_eq!(init["result"]["protocolVersion"], *version);
        assert_eq!(init["result"]["capabilities"]["prompts"], json!({"listChanged": false}));
        assert!(s.handle_line(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#).is_none());
        let before = send(&mut s, json!({"jsonrpc": "2.0", "id": 2, "method": "resources/read", "params": {"uri": "fieldcraft://model"}}));
        let listed = send(&mut s, json!({"jsonrpc": "2.0", "id": 3, "method": "prompts/list"}));
        for params in [json!(null), json!({}), json!({"cursor": null})] {
            let page = send(&mut s, json!({"jsonrpc": "2.0", "id": 3, "method": "prompts/list", "params": params}));
            assert_eq!(page, listed, "absent and null cursors request the same immutable first page");
        }
        let prompts = listed["result"]["prompts"].as_array().unwrap();
        assert_eq!(prompts.len(), sources.len());
        assert!(listed["result"].get("nextCursor").is_none());
        for source in &sources {
            let name = source.file_name().unwrap().to_str().unwrap();
            let prompt = prompts.iter().find(|p| p["name"] == name).unwrap();
            assert_eq!(prompt["name"], name);
            assert!(!prompt["description"].as_str().unwrap().is_empty());
            assert_eq!(prompt["arguments"], json!([]));
            for params in [json!({"name": name}), json!({"name": name, "arguments": {}})] {
                let reply = send(&mut s, json!({"jsonrpc": "2.0", "id": 4, "method": "prompts/get", "params": params}));
                let content = &reply["result"]["messages"][0];
                assert_eq!(content["role"], "user");
                assert_eq!(content["content"]["type"], "text");
                assert!(content["content"]["text"].as_str().unwrap().len() < 64 * 1024);
                assert_eq!(content["content"]["text"], std::fs::read_to_string(source.join("SKILL.md")).unwrap());
            }
        }
        let after = send(&mut s, json!({"jsonrpc": "2.0", "id": 2, "method": "resources/read", "params": {"uri": "fieldcraft://model"}}));
        assert_eq!(before, after, "retrieving instructions must not execute the model");
    }
}

#[test]
fn modelling_references_are_exact_embedded_resources_and_a_fixed_read_allowlist() {
    let mut s = server();
    let prompt = send(&mut s, json!({"jsonrpc": "2.0", "id": 1, "method": "prompts/get", "params": {"name": "fieldcraft-modelling"}}));
    let messages = prompt["result"]["messages"].as_array().unwrap();
    assert_eq!(messages.len(), 4);
    let resources = send(&mut s, json!({"jsonrpc": "2.0", "id": 2, "method": "resources/list"}));
    let resources = resources["result"]["resources"].as_array().unwrap();
    assert_eq!(resources.len(), 5, "two existing resources plus three fixed references");
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../skills/fieldcraft-modelling/references");
    for (message, file) in messages.iter().skip(1).zip(["checks.md", "axial-rod.json", "steady-conductor.json"]) {
        assert_eq!(message["role"], "user");
        assert_eq!(message["content"]["type"], "resource");
        let embedded = &message["content"]["resource"];
        let uri = format!("fieldcraft://skills/fieldcraft-modelling/references/{file}");
        assert_eq!(embedded["uri"], uri);
        let source = std::fs::read_to_string(root.join(file)).unwrap();
        assert!(source.len() < 64 * 1024, "keep the bundled prompt resources bounded and small");
        assert_eq!(embedded["text"], source);
        let listed = resources.iter().find(|resource| resource["uri"] == uri).unwrap();
        assert_eq!(listed["mimeType"], embedded["mimeType"]);
        let reply = send(&mut s, json!({"jsonrpc": "2.0", "id": 3, "method": "resources/read", "params": {"uri": uri}}));
        assert_eq!(reply["result"]["contents"], json!([embedded]));
    }
    for uri in [
        "fieldcraft://skills/fieldcraft-modelling/references/../../../../Cargo.toml",
        "fieldcraft://skills/fieldcraft-modelling/references/%2e%2e/Cargo.toml",
        "file:///etc/passwd",
        "fieldcraft://skills/fieldcraft-modelling/references/not-bundled.json",
    ] {
        let reply = send(&mut s, json!({"jsonrpc": "2.0", "id": 4, "method": "resources/read", "params": {"uri": uri}}));
        assert_eq!(reply["error"]["code"], -32002);
    }
}

#[test]
fn invalid_prompt_requests_are_bounded_protocol_errors_and_leave_the_server_usable() {
    let mut s = server();
    for params in [
        json!(null),
        json!([]),
        json!({}),
        json!({"name": 4}),
        json!({"name": "../SKILL.md"}),
        json!({"name": "nope"}),
        json!({"name": "x".repeat(100_000)}),
        json!({"name": "fieldcraft-modelling", "arguments": null}),
        json!({"name": "fieldcraft-modelling", "arguments": []}),
        json!({"name": "fieldcraft-modelling", "arguments": "text"}),
        json!({"name": "fieldcraft-modelling", "arguments": {"path": "../Cargo.toml"}}),
    ] {
        let reply = send(&mut s, json!({"jsonrpc": "2.0", "id": 1, "method": "prompts/get", "params": params}));
        assert_eq!(reply["error"]["code"], -32602, "{reply}");
        assert!(reply["error"]["message"].as_str().unwrap().len() < 400);
    }
    for params in [
        json!([]),
        json!(false),
        json!(4),
        json!("text"),
        json!({"cursor": "not-a-page"}),
        json!({"cursor": ""}),
        json!({"cursor": 4}),
        json!({"cursor": false}),
        json!({"cursor": []}),
        json!({"cursor": {}}),
    ] {
        let reply = send(&mut s, json!({"jsonrpc": "2.0", "id": 2, "method": "prompts/list", "params": params}));
        assert_eq!(reply["error"]["code"], -32602);
    }
    assert_eq!(send(&mut s, json!({"jsonrpc": "2.0", "id": 3, "method": "ping"}))["result"], json!({}));
    assert_eq!(
        send(&mut s, json!({"jsonrpc": "2.0", "id": 4, "method": "prompts/list", "params": {}}))["result"]["prompts"].as_array().unwrap().len(),
        2
    );
}

/// `select {on_geometry: null}` reaches the window as null, which turns picking on geometry
/// off; leaving the key out keeps the window's setting.
#[test]
fn select_forwards_a_null_on_geometry() {
    let args = |v: Value| v.as_object().cloned().unwrap();
    let p = crate::tools::select_params(&args(json!({"on_geometry": null, "filter": "nodes"}))).unwrap();
    assert_eq!(p, json!({"on_geometry": null, "filter": "nodes"}));
    assert_eq!(crate::tools::select_params(&args(json!({"on_geometry": null}))).unwrap(), json!({"on_geometry": null}));
    let p = crate::tools::select_params(&args(json!({"filter": "nodes", "mode": null}))).unwrap();
    assert_eq!(p, json!({"filter": "nodes"}), "other nulls are still left out");
    assert!(crate::tools::select_params(&args(json!({}))).is_err());
    assert!(crate::tools::check_arguments("select", &json!({"on_geometry": null})).is_ok());
}
