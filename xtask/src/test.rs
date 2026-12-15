//! `cargo xtask test`: build the workspace's tests once, then run every test binary at the same
//! time. `cargo test` runs them one after another, so one slow binary held up all the others;
//! `side` jobs (the wasm check, the doc tests) run alongside on their own thread.

use std::process::{Command, Stdio};
use std::sync::mpsc;
use std::time::Instant;

use crate::{cargo, root};

/// Which tests a run takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tier {
    /// The tests that are not ignored: the trunk gate.
    Gate,
    /// The ignored tests but the nightly and known-failure ones: the monthly heavy run and the release check.
    Heavy,
    /// The ignored tests named `nightly_*` (an hour or more each): the nightly-tests workflow.
    Nightly,
    /// The ignored tests named `known_failure_*` (each names its open issue): on demand only.
    KnownFailure,
}

/// A test is in the nightly tier when it is ignored and the last segment of its path starts with this.
pub const NIGHTLY_TEST_PREFIX: &str = "nightly_";

/// Whether a test path (`module::name`) is in the nightly tier.
pub fn is_nightly(path: &str) -> bool {
    path.rsplit("::").next().unwrap_or(path).starts_with(NIGHTLY_TEST_PREFIX)
}

/// A test is in the known-failure tier when it is ignored and the last segment of its path starts
/// with this; its ignore reason starts `known failure:` and names the open issue.
pub const KNOWN_FAILURE_TEST_PREFIX: &str = "known_failure_";

/// Whether a test path (`module::name`) is in the known-failure tier.
pub fn is_known_failure(path: &str) -> bool {
    path.rsplit("::").next().unwrap_or(path).starts_with(KNOWN_FAILURE_TEST_PREFIX)
}

/// The test paths in libtest's `--list --ignored` output: the lines that end in `: test`.
pub fn ignored_tests(listing: &str) -> Vec<String> {
    listing.lines().filter_map(|line| line.strip_suffix(": test")).map(str::to_string).collect()
}

/// The ignored tests a tier runs; a test whose path contains none of `filters` is left out when
/// `filters` is not empty. `Gate` selects nothing here: its tests are not ignored.
pub fn select(tier: Tier, ignored: &[String], filters: &[&str]) -> Vec<String> {
    ignored
        .iter()
        .filter(|path| match tier {
            Tier::Gate => false,
            Tier::Heavy => !is_nightly(path) && !is_known_failure(path),
            Tier::Nightly => is_nightly(path),
            Tier::KnownFailure => is_known_failure(path),
        })
        .filter(|path| filters.is_empty() || filters.iter().any(|f| path.contains(*f)))
        .cloned()
        .collect()
}

/// A test executable from `cargo test --no-run`.
struct TestBin {
    label: String,
    exe: String,
    dir: String,
}

/// The command that runs test binary `b`, in its package directory.
fn binary(b: &TestBin) -> Command {
    let mut c = Command::new(&b.exe);
    c.current_dir(&b.dir).env("CARGO_MANIFEST_DIR", &b.dir).stdin(Stdio::null());
    c
}

/// Build the tests of `packages` (every workspace package when empty) with `cargo_args` (e.g. `--locked`) and run
/// them in `tier`. The gate passes `test_args` to libtest; the heavy and nightly tiers take them as
/// name filters that narrow the tier. `side` jobs (the gate's wasm check, the heavy tier's doc tests)
/// run alongside in every tier, and a failed one fails the run. Each job prints a line when it ends;
/// a failure prints its whole output.
pub fn run(tier: Tier, packages: &[&str], cargo_args: &[&str], test_args: &[&str], side: Vec<(String, Command)>) -> Result<(), String> {
    let bins = build(packages, cargo_args)?;
    let start = Instant::now();
    let failed = match tier {
        Tier::Gate => {
            let mut jobs: Vec<(String, Command)> = bins
                .iter()
                .map(|b| {
                    let mut c = binary(b);
                    c.args(test_args);
                    (b.label.clone(), c)
                })
                .collect();
            jobs.extend(side);
            parallel(jobs)
        }
        Tier::Heavy => {
            let mut jobs = Vec::new();
            let mut skipped = 0;
            for b in &bins {
                skipped += selected(b, Tier::KnownFailure, test_args)?.len();
                let names = selected(b, Tier::Heavy, test_args)?;
                if names.is_empty() {
                    continue;
                }
                let mut c = binary(b);
                c.args(["--ignored", "--exact"]).args(&names);
                jobs.push((b.label.clone(), c));
            }
            jobs.extend(side);
            println!("skipped {skipped} known failures (cargo xtask test --known-failures runs them)");
            parallel(jobs)
        }
        Tier::Nightly | Tier::KnownFailure => {
            let mut failed = one_by_one(&bins, tier, test_args)?;
            failed.extend(parallel(side));
            failed
        }
    };
    println!("test: {} binaries in {:.1}s", bins.len(), start.elapsed().as_secs_f64());
    if failed.is_empty() { Ok(()) } else { Err(format!("failed: {}", failed.join(", "))) }
}

/// Run each job at once on its own thread, printing each result as it ends. Returns the labels of the failed jobs.
fn parallel(jobs: Vec<(String, Command)>) -> Vec<String> {
    let (tx, rx) = mpsc::channel::<(String, Result<String, String>, f64)>();
    let mut failed = Vec::new();
    std::thread::scope(|scope| {
        for (label, c) in jobs {
            let tx = tx.clone();
            scope.spawn(move || {
                let t0 = Instant::now();
                let _ = tx.send((label, finish(c), t0.elapsed().as_secs_f64()));
            });
        }
        drop(tx);
        for (label, result, secs) in rx {
            match result {
                Ok(summary) => println!("ok    {label:<44} {secs:6.1}s  {summary}"),
                Err(output) => {
                    println!("FAIL  {label:<44} {secs:6.1}s\n{output}");
                    failed.push(label);
                }
            }
        }
    });
    failed
}

/// Run the tests of `tier` (nightly or known failures) one process each, in order, streaming their output, and print each name
/// as it starts so a timeout shows the test that was running. Every test runs even after one fails;
/// returns the failed paths.
fn one_by_one(bins: &[TestBin], tier: Tier, filters: &[&str]) -> Result<Vec<String>, String> {
    let mut failed = Vec::new();
    for b in bins {
        for path in selected(b, tier, filters)? {
            println!("start {:<44} {path}", b.label);
            let t0 = Instant::now();
            let mut c = binary(b);
            c.args(["--ignored", "--exact", path.as_str()]);
            let status = c.status();
            let secs = t0.elapsed().as_secs_f64();
            match status {
                Ok(status) if status.success() => println!("ok    {path} {secs:.1}s"),
                Ok(status) => {
                    println!("FAIL  {path} {secs:.1}s ({status})");
                    failed.push(path);
                }
                Err(e) => {
                    println!("FAIL  {path} {secs:.1}s (failed to spawn: {e})");
                    failed.push(path);
                }
            }
        }
    }
    Ok(failed)
}

/// The tests of `b` that `tier` runs under `filters`, from the binary's own `--list --ignored`.
fn selected(b: &TestBin, tier: Tier, filters: &[&str]) -> Result<Vec<String>, String> {
    let mut c = binary(b);
    c.args(["--list", "--ignored"]);
    let out = c.output().map_err(|e| format!("{}: failed to list its tests: {e}", b.label))?;
    if !out.status.success() {
        return Err(format!("{}: listing its tests exited with {}", b.label, out.status));
    }
    Ok(select(tier, &ignored_tests(&String::from_utf8_lossy(&out.stdout)), filters))
}

/// Run to the end: the last `test result:` line on success, all output on failure.
fn finish(mut c: Command) -> Result<String, String> {
    let out = c.stdin(Stdio::null()).output().map_err(|e| format!("failed to spawn: {e}"))?;
    let stdout = String::from_utf8_lossy(&out.stdout);
    if out.status.success() {
        Ok(stdout.lines().rev().find(|l| l.starts_with("test result:")).unwrap_or("").trim_start_matches("test result: ").to_string())
    } else {
        Err(format!("{stdout}{}\n({})", String::from_utf8_lossy(&out.stderr), out.status))
    }
}

/// `cargo test --workspace --profile ci --no-run` (or `-p` each of `packages`), and the executables
/// it built.
fn build(packages: &[&str], cargo_args: &[&str]) -> Result<Vec<TestBin>, String> {
    let mut c = cargo();
    c.arg("test");
    if packages.is_empty() {
        c.arg("--workspace");
    }
    for p in packages {
        c.args(["-p", p]);
    }
    c.args(["--profile", "ci", "--no-run", "--message-format=json-render-diagnostics"]).args(cargo_args);
    let scope = if packages.is_empty() { "--workspace".to_string() } else { format!("{} packages", packages.len()) };
    eprintln!("$ cargo test {scope} --profile ci --no-run");
    let out = c.stderr(Stdio::inherit()).output().map_err(|e| format!("cargo test --no-run: failed to spawn: {e}"))?;
    if !out.status.success() {
        return Err(format!("cargo test --no-run: exited with {}", out.status));
    }
    let mut bins: Vec<TestBin> = Vec::new();
    for line in String::from_utf8_lossy(&out.stdout).lines() {
        let Ok(m) = serde_json::from_str::<serde_json::Value>(line) else { continue };
        let Some(exe) = m["executable"].as_str().filter(|_| m["reason"] == "compiler-artifact" && m["profile"]["test"] == true) else {
            continue;
        };
        if bins.iter().any(|b| b.exe == exe) {
            continue;
        }
        let manifest = std::path::Path::new(m["manifest_path"].as_str().unwrap_or_default()).to_path_buf();
        let dir = manifest.parent().map(|d| d.to_path_buf()).unwrap_or_else(root);
        let pkg = dir.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let kind = m["target"]["kind"][0].as_str().unwrap_or("");
        let label = format!("{pkg} {kind} {}", m["target"]["name"].as_str().unwrap_or(""));
        bins.push(TestBin { label, exe: exe.to_string(), dir: dir.to_string_lossy().into_owned() });
    }
    if bins.is_empty() {
        return Err("cargo test --no-run built no test executables".into());
    }
    Ok(bins)
}

/// The command line of `xtask test`, split at the first `--` into the cargo part (`-p`/`--package
/// <crate>`, repeatable, are taken out as the packages; the rest are cargo args) and the test args.
pub struct TestArgs<'a> {
    pub packages: Vec<&'a str>,
    pub cargo_args: Vec<&'a str>,
    pub test_args: Vec<&'a str>,
}

/// Split `args` (after the tier flag). A `-p` or `--package` without a crate name is an error.
pub fn split_args<'a>(args: &[&'a str]) -> Result<TestArgs<'a>, String> {
    let (cargo_part, test_args) = args.iter().position(|a| *a == "--").map_or((args, &[][..]), |i| (&args[..i], &args[i + 1..]));
    let (mut packages, mut cargo_args) = (Vec::new(), Vec::new());
    let mut it = cargo_part.iter().copied();
    while let Some(a) = it.next() {
        if a == "-p" || a == "--package" {
            packages.push(it.next().ok_or_else(|| format!("test: `{a}` needs a crate name"))?);
        } else {
            cargo_args.push(a);
        }
    }
    Ok(TestArgs { packages, cargo_args, test_args: test_args.to_vec() })
}

/// The doc tests (`cargo test --doc`) of `packages` (the workspace when empty), to run as a side job.
pub fn doc_tests(packages: &[&str], cargo_args: &[&str], test_args: &[&str]) -> (String, Command) {
    let mut c = cargo();
    c.args(["test", "--profile", "ci", "--doc"]);
    if packages.is_empty() {
        c.arg("--workspace");
    }
    for p in packages {
        c.args(["-p", p]);
    }
    c.args(cargo_args).arg("--").args(test_args);
    ("doc tests".into(), c)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tier_is_the_last_path_segment() {
        assert!(is_nightly("fv::nightly_x"));
        assert!(is_nightly("nightly_x"));
        assert!(!is_nightly("lid_nightly_check"));
        assert!(!is_nightly("nightly_cases::x"));
        assert!(!is_nightly("tests::a_nightly_b"));
    }

    #[test]
    fn the_known_failure_tier_is_the_last_path_segment() {
        assert!(is_known_failure("sample::known_failure_x"));
        assert!(is_known_failure("known_failure_x"));
        assert!(!is_known_failure("known_failure_cases::x"));
        assert!(!is_known_failure("tests::a_known_failure_b"));
    }

    #[test]
    fn heavy_skips_known_failures_and_their_tier_runs_only_them() {
        let ignored: Vec<String> = ["a::slow", "a::known_failure_x", "a::nightly_long"].map(String::from).to_vec();
        assert_eq!(select(Tier::Heavy, &ignored, &[]), ["a::slow"]);
        assert_eq!(select(Tier::KnownFailure, &ignored, &[]), ["a::known_failure_x"]);
        assert_eq!(select(Tier::KnownFailure, &ignored, &["zzz"]), Vec::<String>::new());
        assert_eq!(select(Tier::Nightly, &ignored, &[]), ["a::nightly_long"]);
    }

    #[test]
    fn the_listing_keeps_tests_only() {
        let listing = "fv::a: test\nfv::b: test\nlbm::c: test\nfv::bench: benchmark\n\n3 tests, 1 benchmarks\n";
        assert_eq!(ignored_tests(listing), ["fv::a", "fv::b", "lbm::c"]);
    }

    #[test]
    fn heavy_and_nightly_split_the_ignored_tests() {
        let ignored: Vec<String> = ["a::slow", "a::nightly_long", "lid_nightly_check", "nightly_cases::x"].map(String::from).to_vec();
        assert_eq!(select(Tier::Heavy, &ignored, &[]), ["a::slow", "lid_nightly_check", "nightly_cases::x"]);
        assert_eq!(select(Tier::Nightly, &ignored, &[]), ["a::nightly_long"]);
    }

    #[test]
    fn packages_are_taken_out_of_the_cargo_args() {
        let a = split_args(&["-p", "fieldcraft-fv", "--locked", "--package", "fieldcraft-lbm", "--", "slow"]).unwrap();
        assert_eq!(a.packages, ["fieldcraft-fv", "fieldcraft-lbm"]);
        assert_eq!(a.cargo_args, ["--locked"]);
        assert_eq!(a.test_args, ["slow"]);
        let none = split_args(&[]).unwrap();
        assert!(none.packages.is_empty() && none.cargo_args.is_empty() && none.test_args.is_empty());
        assert!(split_args(&["--locked", "-p"]).is_err());
        // A `-p` after `--` belongs to libtest, not to cargo.
        assert!(split_args(&["--", "-p", "x"]).unwrap().packages.is_empty());
    }

    #[test]
    fn filters_narrow_a_tier() {
        let ignored: Vec<String> = ["fv::nightly_a", "lbm::nightly_b", "fv::slow"].map(String::from).to_vec();
        assert_eq!(select(Tier::Nightly, &ignored, &["fv"]), ["fv::nightly_a"]);
        assert_eq!(select(Tier::Heavy, &ignored, &["fv"]), ["fv::slow"]);
    }
}
