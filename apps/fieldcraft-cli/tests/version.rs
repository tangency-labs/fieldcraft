//! `fieldcraft-cli --version`, which the release packaging runs to check each build: the version
//! the build was packaged as (`FIELDCRAFT_VERSION`, a nightly's suffix included), else the crate's.

use std::process::Command;

/// The version the build was given, written out here rather than taken from the code under test.
fn packaged() -> &'static str {
    match option_env!("FIELDCRAFT_VERSION") {
        Some(v) if !v.is_empty() => v,
        _ => env!("CARGO_PKG_VERSION"),
    }
}

#[test]
fn version_prints_the_packaged_version() {
    for flag in ["--version", "-V"] {
        let out = Command::new(env!("CARGO_BIN_EXE_fieldcraft-cli")).arg(flag).output().unwrap();
        assert!(out.status.success(), "{flag}: {out:?}");
        assert_eq!(String::from_utf8_lossy(&out.stdout).trim(), format!("fieldcraft-cli {}", packaged()));
    }
}

/// `--verbose` and `--json` add what the binary was built from. The target, the profile and the compiler are always
/// known; the commit only when the build named one or ran in the repository.
#[test]
fn version_says_what_it_was_built_from() {
    let run = |args: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_fieldcraft-cli")).args(args).output().unwrap();
        (out.status.success(), String::from_utf8(out.stdout).unwrap())
    };
    let (ok, text) = run(&["--version", "--json"]);
    assert!(ok, "{text}");
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(v["version"], packaged());
    for key in ["target", "profile", "rustc"] {
        assert!(v[key].as_str().is_some_and(|s| !s.is_empty()), "{key}: {v}");
    }
    assert!(v["rustc"].as_str().unwrap().starts_with("rustc "), "{v}");
    let commit = v.get("commit").unwrap();
    assert!(commit.is_null() || commit.as_str().is_some_and(|c| c.len() >= 7 && c.bytes().all(|b| b.is_ascii_hexdigit())), "{v}");
    assert!(v["modified"].is_null() || v["modified"].is_boolean(), "{v}");

    let (ok, text) = run(&["--version", "--verbose"]);
    assert!(ok, "{text}");
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.first(), Some(&format!("fieldcraft-cli {}", packaged()).as_str()));
    for (line, key) in lines.iter().skip(1).zip(["commit: ", "modified: ", "target: ", "profile: ", "rustc: "]) {
        assert!(line.starts_with(key), "{text}");
    }
    assert_eq!(lines.len(), 6, "{text}");
    assert!(!run(&["--version", "--other"]).0);
}
