//! Records what this build is made from, for `src/lib.rs`: the target, the profile, the compiler, and the commit
//! with whether the sources had changes since. The commit is the one the build names (`FIELDCRAFT_BUILD_SHA`,
//! packaging/env.sh), else the one git gives when this workspace is a repository of its own. What cannot be found
//! is left out, and the build goes on. Nothing reaches the network.
#![forbid(unsafe_code)]

use std::path::{Path, PathBuf};
use std::process::Command;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=FIELDCRAFT_BUILD_SHA");
    let root = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR")?).join("../..");
    let (commit, modified) = match std::env::var("FIELDCRAFT_BUILD_SHA") {
        Ok(given) if !given.trim().is_empty() => named(given.trim()),
        _ => repository(&root).unwrap_or_default(),
    };
    record("COMMIT", commit);
    record("MODIFIED", modified.map(|m| m.to_string()));
    record("TARGET", std::env::var("TARGET").ok());
    record("PROFILE", std::env::var("PROFILE").ok());
    record("RUSTC", std::env::var_os("RUSTC").and_then(|rustc| output(Command::new(rustc).arg("--version"))));
    Ok(())
}

fn record(name: &str, value: Option<String>) {
    if let Some(v) = value.filter(|v| !v.is_empty() && !v.contains('\n')) {
        println!("cargo:rustc-env=FIELDCRAFT_BUILD_INFO_{name}={v}");
    }
}

/// What the command prints, when it succeeds.
fn output(command: &mut Command) -> Option<String> {
    let out = command.output().ok().filter(|o| o.status.success())?;
    Some(String::from_utf8(out.stdout).ok()?.trim().to_string())
}

/// The commit a packager names: a hash, with `-dirty` after it when the tree had changes (Nix's `dirtyRev`).
fn named(given: &str) -> (Option<String>, Option<bool>) {
    let (hash, dirty) = given.strip_suffix("-dirty").map_or((given, None), |h| (h, Some(true)));
    // A whole SHA-1 or SHA-256 name: an abbreviation may stop being one commit's.
    let known = matches!(hash.len(), 40 | 64) && hash.bytes().all(|b| b.is_ascii_hexdigit());
    if known { (Some(hash.to_string()), dirty) } else { (None, None) }
}

/// The commit checked out at `root`, and whether what the binaries are built from differs from it. None without git,
/// or when `root` only lies inside another repository (an unpacked source archive).
fn repository(root: &Path) -> Option<(Option<String>, Option<bool>)> {
    let git = |args: &[&str]| {
        let mut command = Command::new("git");
        // A hook's own repository is not this one, and reading a status must not take the index's lock.
        for own in ["GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR", "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES"] {
            command.env_remove(own);
        }
        command.env("GIT_OPTIONAL_LOCKS", "0");
        output(command.arg("-C").arg(root).args(args))
    };
    let top = git(&["rev-parse", "--show-toplevel"])?;
    if std::fs::canonicalize(top).ok()? != std::fs::canonicalize(root).ok()? {
        return None;
    }
    // The log of HEAD grows with every commit and checkout; without one (`core.logAllRefUpdates=false`) the branch moves.
    let branch = git(&["symbolic-ref", "-q", "HEAD"]);
    let place = |name: &str| git(&["rev-parse", "--git-path", name]).map(|p| root.join(p));
    let watched = ["HEAD", "logs/HEAD", "packed-refs"].into_iter().filter_map(place).filter(|p| p.exists());
    // A branch that is only packed gets a file of its own with its next commit: its folder changes then.
    let branch = branch.as_deref().and_then(place).and_then(|p| p.ancestors().find(|p| p.exists()).map(Path::to_path_buf));
    for path in watched.chain(branch) {
        println!("cargo:rerun-if-changed={}", path.display());
    }
    let sources = sources(root);
    for path in &sources {
        println!("cargo:rerun-if-changed={}", root.join(path).display());
    }
    // A new file counts: the icons and the locales are found by listing their folders.
    let mut status = vec!["status", "--porcelain", "--untracked-files=all", "--"];
    status.extend(sources.iter().map(String::as_str));
    Some((git(&["rev-parse", "HEAD"]), git(&status).map(|changes| !changes.is_empty())))
}

/// What the binaries are built from, relative to `root`: the manifests, every crate's sources and the files they embed
/// (not its tests).
fn sources(root: &Path) -> Vec<String> {
    let mut found: Vec<String> =
        ["Cargo.toml", "Cargo.lock", ".cargo/config.toml", "skills", "assets/app-icon", "assets/icons"].map(String::from).into();
    // The samples' recipes, of the corpus.
    let samples = ["cantilever-i-beam", "cooling-enclosure", "cooling-heat-sink", "filleted-bracket", "filleted-bracket-blocks"];
    found.extend(samples.map(|name| format!("tests/corpus/{name}/recipe.json")));
    for group in ["crates", "apps"] {
        for entry in std::fs::read_dir(root.join(group)).into_iter().flatten().flatten() {
            let Ok(name) = entry.file_name().into_string() else { continue };
            for part in ["Cargo.toml", "build.rs", "src", "data", "fonts", "locales", "samples", "thumbnails"] {
                if entry.path().join(part).exists() {
                    found.push(format!("{group}/{name}/{part}"));
                }
            }
        }
    }
    found.sort();
    found
}
