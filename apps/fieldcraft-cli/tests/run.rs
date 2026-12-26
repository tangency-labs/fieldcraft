//! `fieldcraft-cli run` on a saved model: a project with a saved render writes its clip with no
//! script of its own beyond opening it and naming the render (#646).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use fieldcraft_engine::Session;
use serde_json::{Value, json};

/// A folder removed when the test ends, passed or not.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("fieldcraft-cli-run-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn cli(crash_dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fieldcraft-cli")).args(args).env("FIELDCRAFT_CRASH_DIR", crash_dir).output().unwrap()
}

#[test]
fn a_saved_render_writes_its_clip_from_the_cli() {
    let d = std::env::temp_dir().join(format!("fieldcraft-cli-run-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    // A small sheared gap, solved, shown on a slice and kept with a view and a render.
    let periodic = json!({"type": "periodic"});
    let mut s = Session::default();
    s.run_script(&json!([
        {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
        {"command": "model.fluid_domain.create", "params": {"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125,
            "faces": {"x_min": periodic, "x_max": periodic, "z_min": periodic, "z_max": periodic}}},
        {"command": "model.fluid_domain.boundary", "params": {"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0]}}},
        {"command": "model.step.create", "params": {"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "end_time": 50, "frames": 4}}},
        {"command": "solve.fluid", "params": {}},
        {"command": "results.slice", "params": {"axis": "z"}},
        {"command": "view.save", "params": {"name": "Gap", "camera": {"yaw": -30, "pitch": 20, "fit": true}}},
        {"command": "results.render.save", "params": {"name": "Shear clip", "view": "Gap", "size": [80, 48], "caption": "Couette flow"}},
    ]))
    .unwrap();
    let model = d.join("gap.fieldcraft");
    s.execute("file.save_as", &json!({"path": model})).unwrap();

    let script = d.join("render.json");
    let clip = d.join("clip.mp4");
    std::fs::write(
        &script,
        json!([
            {"command": "file.open", "params": {"path": model}},
            {"command": "results.export.animation", "params": {"render": "Shear clip", "path": clip}},
        ])
        .to_string(),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_fieldcraft-cli")).arg("run").arg(&script).env("FIELDCRAFT_GPU", "cpu").output().unwrap();
    let text = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success(), "{text}");
    for n in 0..5 {
        assert!(d.join(format!("clip_{n:05}.png")).is_file(), "picture {n}: {text}");
    }
    assert!(!d.join("clip_00005.png").exists());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn run_with_results_prints_each_command_reply_in_order() {
    let dir = TempDir::new("results-ok");
    let script = dir.0.join("ok.json");
    std::fs::write(
        &script,
        json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
            {"command": "model.info", "params": {}},
        ])
        .to_string(),
    )
    .unwrap();
    let script_arg = script.to_str().unwrap();

    // Flag after or before the script path prints a JSON array of each step's reply in order.
    for args in [[script_arg, "--results"], ["--results", script_arg]] {
        let out = cli(&dir.0, &["run", args[0], args[1]]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{args:?}: {stderr}");
        let replies: Value = serde_json::from_slice(&out.stdout).unwrap();
        let arr = replies.as_array().expect("expected JSON array for --results");
        assert_eq!(arr.len(), 3);
        assert_eq!(arr[0], json!({"label": 1}));
        assert_eq!(arr[1], json!({"label": 2}));
        assert_eq!(arr[2]["nodes"], 2);
    }

    // Without --results, default output (`model.info`) is unchanged.
    let out = cli(&dir.0, &["run", script_arg]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let summary: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(summary.is_object(), "expected model.info object without --results, got {summary}");
    assert_eq!(summary["nodes"], 2);

    // An empty script with --results prints an empty JSON array.
    let empty = dir.0.join("empty.json");
    std::fs::write(&empty, "[]").unwrap();
    let out = cli(&dir.0, &["run", empty.to_str().unwrap(), "--results"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let replies: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(replies, json!([]));
}

#[test]
fn run_with_results_on_step_failure_prints_prior_replies_and_error() {
    let dir = TempDir::new("results-fail");
    let script = dir.0.join("fail.json");
    std::fs::write(
        &script,
        json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]}},
            {"command": "mesh.node.add", "params": {"label": 5, "xyz": [2, 0, 0]}},
        ])
        .to_string(),
    )
    .unwrap();
    let script_arg = script.to_str().unwrap();

    // With --results: non-zero exit, prior replies preserved, and {step, command, error}.
    let out = cli(&dir.0, &["run", script_arg, "--results"]);
    assert_eq!(out.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("step 3 (mesh.element.add)"), "{stderr}");
    let printed: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(printed["results"], json!([{"label": 1}, {"label": 2}]));
    assert_eq!(printed["error"]["step"], 3);
    assert_eq!(printed["error"]["command"], "mesh.element.add");
    assert!(printed["error"]["error"].as_str().is_some_and(|e| !e.is_empty()), "{printed}");

    // Without --results: non-zero exit, error on stderr, nothing on stdout.
    let plain = cli(&dir.0, &["run", script_arg]);
    assert_eq!(plain.status.code(), Some(1));
    assert!(plain.stdout.is_empty(), "expected empty stdout on failure without --results");
    assert!(String::from_utf8_lossy(&plain.stderr).contains("step 3 (mesh.element.add)"));

    // A step missing `command` omits `command` in `error` while preserving prior replies.
    let nameless = dir.0.join("nameless.json");
    std::fs::write(&nameless, json!([{"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}}, {"params": {}}]).to_string()).unwrap();
    let out = cli(&dir.0, &["run", nameless.to_str().unwrap(), "--results"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("step 2: no `command`"));
    let printed: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(printed["results"], json!([{"label": 1}]));
    assert_eq!(printed["error"], json!({"step": 2, "error": "no `command`"}));
}

#[test]
fn run_rejects_bad_arguments() {
    let dir = TempDir::new("bad-args");
    let script = dir.0.join("one.json");
    std::fs::write(&script, "[]").unwrap();
    let s = script.to_str().unwrap();

    for args in [vec!["run"], vec!["run", "--results"], vec!["run", s, "--unknown"], vec!["run", s, s]] {
        let out = cli(&dir.0, &args);
        assert_eq!(out.status.code(), Some(1), "{args:?}");
        assert!(out.stdout.is_empty(), "{args:?}");
        assert!(!out.stderr.is_empty(), "{args:?}");
    }
}

/// SIGTERM during a fluid run saves it at the step it had reached and replies with the result so
/// far; the script's next command does not run (#909).
#[cfg(unix)]
#[test]
fn a_terminated_fluid_run_saves_where_it_is() {
    let d = TempDir::new("sigterm");
    let (script, restart) = (d.0.join("script.json"), d.0.join("gap.restart"));
    let periodic = json!({"type": "periodic"});
    let steps = json!([
        {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
        {"command": "model.fluid_domain.create", "params": {"name": "Gap", "material": "Oil", "min": [0, 0, 0], "max": [0.125, 1, 0.125], "spacing": 0.125,
            "faces": {"x_min": periodic, "x_max": periodic, "z_min": periodic, "z_max": periodic}}},
        {"command": "model.fluid_domain.boundary", "params": {"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [0.1, 0, 0]}}},
        {"command": "model.step.create", "params": {"name": "Shear", "procedure": {"type": "fluid", "domain": "Gap", "steps": 10_000_000, "frames": 4}}},
        {"command": "solve.fluid", "params": {"backend": "cpu", "threads": 1, "checkpoint": restart, "checkpoint_every": 1000}},
        {"command": "model.info", "params": {}},
    ]);
    std::fs::write(&script, steps.to_string()).unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_fieldcraft-cli"))
        .args(["run", script.to_str().unwrap(), "--results"])
        .env("FIELDCRAFT_CRASH_DIR", d.0.join("crashes"))
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    // The first save says the run is under way.
    let started = std::time::Instant::now();
    while !restart.exists() && started.elapsed().as_secs() < 60 && child.try_wait().unwrap().is_none() {
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    let sent = Command::new("kill").args(["-TERM", &child.id().to_string()]).status().unwrap();
    assert!(sent.success() && restart.exists());
    // A signal that does nothing would leave all the steps to run.
    let sent_at = std::time::Instant::now();
    while child.try_wait().unwrap().is_none() {
        if sent_at.elapsed().as_secs() >= 60 {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("still running a minute after SIGTERM");
        }
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    let out = child.wait_with_output().unwrap();
    let report: Value = serde_json::from_slice(&out.stdout).unwrap_or_else(|e| panic!("{e}: {}", String::from_utf8_lossy(&out.stderr)));
    let results = report["results"].as_array().unwrap();
    let solved = results.last().unwrap();
    assert_eq!((results.len(), &solved["stop"]["by"]), (5, &json!("interrupt")), "{report}");
    assert_eq!(solved["last_checkpoint"]["step"], solved["steps"], "{solved}");
    assert!(!out.status.success(), "the script did not finish");
}
