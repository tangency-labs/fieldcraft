//! fieldcraft-cli commands
//! fieldcraft-cli run <script.json> [--results]
//! fieldcraft-cli snapshot <script.json> --out shot.png [--view V | --camera JSON] [--size WxH] [--section x|y|z[=V]] [--field F] [--style S] [--legend]
//! fieldcraft-cli features
//! fieldcraft-cli mcp [--connect ADDR | --headless] [--automation-read-root DIR] [--automation-write-root DIR]
//! fieldcraft-cli crashes [list [--json] | show <id> | replay <id> | dir | clear [<id>]]
//! fieldcraft-cli update --check | --install
//! fieldcraft-cli --version [--verbose | --json]
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

mod crashes;
mod snapshot;
mod update;

use std::io::{self, Write};
use std::path::Path;
use std::process::ExitCode;

use fieldcraft_engine::Session;
use serde_json::json;

const USAGE: &str = "\
usage:
  fieldcraft-cli commands              list every command with its parameters
  fieldcraft-cli commands --json       the same as JSON, each command's parameters as JSON Schema
  fieldcraft-cli run <script.json> [--results]
                                       run a script (a JSON array of {\"command\", \"params\"})
                                       and print the model summary; --results prints each
                                       step's reply as a JSON array (or {results, error} when
                                       a step fails)
  fieldcraft-cli snapshot <script.json> --out FILE.png [--view V | --camera JSON]
                      [--size WxH] [--section x|y|z[=VALUE]] [--field FIELD]
                      [--style shaded_edges|shaded|wireframe] [--legend]
                                       run a script and draw the model to a PNG with no
                                       window: the viewport's GPU pipeline on a hardware or
                                       software GPU, else the CPU rasterizer (FIELDCRAFT_GPU=
                                       auto|hardware|software|cpu); V: iso (default), x, y, z,
                                       front, back, left, right, top, bottom; size 1280x800;
                                       --section cuts the model by a plane, closing the cut (at the
                                       mesh's middle, or VALUE); --field contours a nodal
                                       field of the solved step (results.contour);
                                       --style picks the draw style (default: the script's view.style, initially shaded_edges, or shaded_edges for external views), shaded (no mesh lines),
                                       or wireframe; --legend draws the contour legend under it;
                                       --camera '{\"yaw\":30,\"pitch\":20,\"target\":...,
                                       \"fit\":true,\"fov\":35}' aims as MCP screenshot's camera
                                       (default target: the model's centre of mass)
  fieldcraft-cli features              print docs/features.md (every capability, ready or
                                       coming soon) from the capability catalogue
  fieldcraft-cli mcp [options]         serve the Model Context Protocol on stdin/stdout
                                       (docs/mcp.md):
      --headless                       an in-process session (the default)
      --connect ADDR                   drive the app at ADDR (`fieldcraft --control PORT`);
                                       headless when it cannot be reached
      --automation-read-root DIR       files may be read only inside DIR
      --automation-write-root DIR      files may be written only inside DIR (with either root,
                                       the access a root left out is not granted)
  fieldcraft-cli crashes [list|show <id>|replay <id>|dir|clear [<id>]]
                                       local crash reports and solver diagnostics
                                       (docs/crash-reports.md): list them (--json), show one,
                                       replay a crash (does it happen again?),
                                       print their folder, delete them
  fieldcraft-cli update --check        is a newer FieldCraft published? (app.update.check; JSON)
  fieldcraft-cli update --install      download the latest release, verify its signature and
                                       checksum, and install it over this copy (docs/updates.md)
  fieldcraft-cli --version [--verbose|--json]
                                       print the version; --verbose adds what it was built
                                       from (commit, target, profile, compiler), --json gives
                                       the same as JSON (app.version)
";

/// Why a subcommand failed.
pub enum Error {
    /// Writing its output to stdout failed. A reader that stopped early (`fieldcraft-cli
    /// commands | head`) is not a failure: [`main`] ends quietly on [`io::ErrorKind::BrokenPipe`].
    /// `?` on an [`io::Error`] lands here, so other I/O (reading a script, a crash folder) turns
    /// its error into a [`Error::Message`] where it happens.
    Output(io::Error),
    /// Anything else, as the message `main` prints.
    Message(String),
}

impl From<io::Error> for Error {
    fn from(e: io::Error) -> Self {
        Self::Output(e)
    }
}

impl From<String> for Error {
    fn from(message: String) -> Self {
        Self::Message(message)
    }
}

impl From<&str> for Error {
    fn from(message: &str) -> Self {
        Self::Message(message.to_string())
    }
}

/// Largest script accepted (bytes).
const MAX_SCRIPT_BYTES: u64 = 256 * 1024 * 1024;

fn main() -> ExitCode {
    // What this binary was built from, for `app.version` and a solve's provenance.
    fieldcraft_engine::provenance::register(fieldcraft_engine::provenance::Build {
        commit: fieldcraft_build_info::COMMIT,
        modified: fieldcraft_build_info::modified(),
        target: fieldcraft_build_info::TARGET,
        profile: fieldcraft_build_info::PROFILE,
        rustc: fieldcraft_build_info::RUSTC,
    });
    // The lattice Boltzmann GPU backend, for `solve.fluid` with `backend: "gpu"` (scripts and MCP).
    fieldcraft_lbm_gpu::register();
    // The finite-volume GPU stepper, for `solve.fluid` on a finite-volume step.
    fieldcraft_fv_gpu::register();
    fieldcraft_mesh_gpu::register();
    // Pictures commands draw themselves (results.export.animation), with the viewport's pipeline.
    fieldcraft_mcp::register_drawer();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut out = io::stdout().lock();
    match command(&args, &mut out).and_then(|()| Ok(out.flush()?)) {
        Ok(()) => ExitCode::SUCCESS,
        // Whoever read the output has had enough: the output ends here, and that is no error.
        Err(Error::Output(e)) if e.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(Error::Output(e)) => {
            eprintln!("error: writing to stdout: {e}");
            ExitCode::FAILURE
        }
        Err(Error::Message(e)) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

/// Run the subcommand `args` name, writing its output to `out`.
fn command(args: &[String], out: &mut impl Write) -> Result<(), Error> {
    match args.first().map(String::as_str) {
        Some("commands") if args.get(1).map(String::as_str) == Some("--json") => {
            let all: Vec<_> = fieldcraft_engine::commands().iter().map(fieldcraft_engine::CommandSpec::listing).collect();
            writeln!(out, "{}", serde_json::to_string_pretty(&all).map_err(|e| e.to_string())?)?;
        }
        Some("commands") => {
            for c in fieldcraft_engine::commands() {
                writeln!(out, "{:<24} {:<18} {}", c.id, c.label, c.params)?;
            }
        }
        Some("features") => write!(out, "{}", fieldcraft_engine::catalogue::features_page())?,
        Some("mcp") => mcp(args.get(1..).unwrap_or(&[]), out)?,
        Some("crashes") => crashes::run(args.get(1..).unwrap_or(&[]), out)?,
        Some("update") => update::run(args.get(1..).unwrap_or(&[]), out)?,
        Some("snapshot") => snapshot::run(args.get(1..).unwrap_or(&[]), out)?,
        Some("run") => run(args.get(1..).unwrap_or(&[]), out)?,
        Some("-V" | "--version") => version(args.get(1..).unwrap_or(&[]), out)?,
        Some("-h" | "--help" | "help") | None => write!(out, "{USAGE}")?,
        Some(other) => return Err(format!("unknown command `{other}`\n\n{USAGE}").into()),
    }
    Ok(())
}

/// `--version`: the version alone, or with what this binary was built from.
fn version(args: &[String], out: &mut impl Write) -> Result<(), Error> {
    let build = fieldcraft_engine::provenance::build();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    match args.as_slice() {
        [] => writeln!(out, "fieldcraft-cli {}", fieldcraft_update::VERSION)?,
        ["--json"] => writeln!(out, "{}", serde_json::to_string_pretty(&build).map_err(|e| e.to_string())?)?,
        ["--verbose"] => {
            writeln!(out, "fieldcraft-cli {}", fieldcraft_update::VERSION)?;
            for key in ["commit", "modified", "target", "profile", "rustc"] {
                let value = match &build[key] {
                    serde_json::Value::Null => "unknown".to_string(),
                    serde_json::Value::String(s) => s.clone(),
                    other => other.to_string(),
                };
                writeln!(out, "{key}: {value}")?;
            }
        }
        _ => return Err("--version takes --verbose or --json".into()),
    }
    Ok(())
}

/// The `mcp` options: each given once, as `--flag value` or `--flag=value`.
fn mcp_options(args: &[String]) -> Result<fieldcraft_mcp::Options, String> {
    let mut connect = None;
    let mut headless = false;
    let mut read = None;
    let mut write = None;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f, Some(v.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || inline.clone().or_else(|| it.next().cloned()).filter(|v| !v.is_empty()).ok_or_else(|| format!("{flag} needs a value"));
        let slot = match flag {
            "--headless" if inline.is_none() => {
                if std::mem::replace(&mut headless, true) {
                    return Err("--headless is given twice".into());
                }
                continue;
            }
            "--connect" => &mut connect,
            "--automation-read-root" => &mut read,
            "--automation-write-root" => &mut write,
            other => return Err(format!("mcp: unknown option `{other}`\n\n{USAGE}")),
        };
        if slot.replace(value()?).is_some() {
            return Err(format!("{flag} is given twice"));
        }
    }
    if headless && connect.is_some() {
        return Err("--connect and --headless exclude each other".into());
    }
    let roots = match (&read, &write) {
        (None, None) => fieldcraft_io::roots::Roots::default(),
        _ => fieldcraft_io::roots::Roots::new(read.as_deref().map(Path::new), write.as_deref().map(Path::new)).map_err(|e| e.to_string())?,
    };
    // A failed or stopped solve leaves a record in the crash folder (docs/crash-reports.md).
    Ok(fieldcraft_mcp::Options { connect, roots, solver_diagnostics: fieldcraft_engine::crash::default_dir() })
}

fn mcp(args: &[String], out: &mut impl Write) -> Result<(), Error> {
    let (backend, note) = fieldcraft_mcp::backend(mcp_options(args)?)?;
    if let Some(note) = note {
        eprintln!("fieldcraft-cli mcp: {note}");
    }
    let mut server = fieldcraft_mcp::Server::new(backend);
    // `serve` returns a failed read of stdin and a failed write of a reply alike, and it stops
    // at the first one; only the writer knows which one it was.
    let mut out = Noting { out, failed: false };
    match server.serve(io::stdin().lock(), &mut out) {
        Ok(()) => Ok(()),
        Err(e) if out.failed => Err(Error::Output(e)),
        Err(e) => Err(Error::Message(format!("mcp: {e}"))),
    }
}

/// A writer that notes whether a write failed (an interrupted one is retried, not a failure).
struct Noting<'a, W> {
    out: &'a mut W,
    failed: bool,
}

impl<W: Write> Noting<'_, W> {
    fn note<T>(&mut self, result: io::Result<T>) -> io::Result<T> {
        if let Err(e) = &result {
            self.failed |= e.kind() != io::ErrorKind::Interrupted;
        }
        result
    }
}

impl<W: Write> Write for Noting<'_, W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let result = self.out.write(buf);
        self.note(result)
    }

    fn flush(&mut self) -> io::Result<()> {
        let result = self.out.flush();
        self.note(result)
    }
}

/// The JSON report of a picture: what drew it and what it shows (the MCP `screenshot` reply's
/// fields).
pub fn picture_report(r: &fieldcraft_gpu::Renderer, shown: &fieldcraft_engine::view::Shown) -> serde_json::Value {
    fieldcraft_mcp::picture_report(r, shown)
}

/// Read and run the script at `path`, recording any solver diagnostic.
fn run_script_file(path: &str) -> Result<(Session, fieldcraft_engine::ScriptRun), String> {
    let size = std::fs::metadata(path).map_err(|e| format!("{path}: {e}"))?.len();
    if size > MAX_SCRIPT_BYTES {
        return Err(format!("{path}: larger than {} MB", MAX_SCRIPT_BYTES / (1024 * 1024)));
    }
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let script: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    // A failed or stopped solve leaves a record in the crash folder (docs/crash-reports.md).
    let mut session = Session::default();
    session.solver_diagnostics = fieldcraft_engine::crash::default_dir();
    let run = session.run_script_kept(&script, |_| ());
    if let Some(report) = session.take_solver_diagnostic() {
        eprintln!("fieldcraft-cli: solver diagnostic {}", report.display());
    }
    let run = run.map_err(|e| e.to_string())?;
    Ok((session, run))
}

/// The session after running the script at `path`.
fn session_of(path: &str) -> Result<Session, String> {
    let (session, run) = run_script_file(path)?;
    if let Some(failure) = run.failure {
        return Err(failure.into_error().to_string());
    }
    Ok(session)
}

/// Parse `run`'s arguments: `<script.json>` and optional `--results` (in any order).
fn run_options(args: &[String]) -> Result<(&str, bool), String> {
    let mut script = None;
    let mut results = false;
    for arg in args {
        if arg == "--results" {
            results = true;
        } else if arg.starts_with("--") {
            return Err(format!("run: unknown option `{arg}`\n\n{USAGE}"));
        } else if script.replace(arg.as_str()).is_some() {
            return Err(format!("run takes one script, not `{arg}` too\n\n{USAGE}"));
        }
    }
    let script = script.ok_or_else(|| format!("run needs a script\n\n{USAGE}"))?;
    Ok((script, results))
}

fn write_json(out: &mut impl Write, value: &serde_json::Value) -> Result<(), Error> {
    writeln!(out, "{}", serde_json::to_string_pretty(value).map_err(|e| e.to_string())?)?;
    Ok(())
}

fn run(args: &[String], out: &mut impl Write) -> Result<(), Error> {
    let (path, results) = run_options(args)?;
    let (mut session, script_run) = run_script_file(path)?;
    if !results {
        if let Some(failure) = script_run.failure {
            return Err(failure.into_error().to_string().into());
        }
        let info = session.execute("model.info", &json!({})).map_err(|e| e.to_string())?;
        return write_json(out, &info);
    }
    if let Some(failure) = script_run.failure {
        let report = json!({
            "results": script_run.results,
            "error": failure.to_json(),
        });
        write_json(out, &report)?;
        out.flush()?;
        return Err(failure.into_error().to_string().into());
    }
    write_json(out, &serde_json::Value::Array(script_run.results))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opts(args: &[&str]) -> Result<fieldcraft_mcp::Options, String> {
        mcp_options(&args.iter().map(|s| s.to_string()).collect::<Vec<_>>())
    }

    /// A reader that goes away after the first line, counting the writes made to it.
    struct ClosesAfterOneLine {
        writes: usize,
    }

    impl Write for ClosesAfterOneLine {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.writes += 1;
            if self.writes > 1 {
                return Err(io::ErrorKind::BrokenPipe.into());
            }
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn the_output_stops_at_the_first_failed_write() {
        let mut out = ClosesAfterOneLine { writes: 0 };
        let r = command(&["commands".to_string()], &mut out);
        assert!(matches!(r, Err(Error::Output(ref e)) if e.kind() == io::ErrorKind::BrokenPipe));
        // The first line, then the one that failed: nothing written after the reader is gone.
        assert_eq!(out.writes, 2);
    }

    #[test]
    fn mcp_options_are_checked() {
        let dir = std::env::temp_dir();
        let d = dir.to_string_lossy();
        assert!(opts(&[]).unwrap().connect.is_none());
        assert_eq!(opts(&["--connect", "127.0.0.1:7070"]).unwrap().connect.as_deref(), Some("127.0.0.1:7070"));
        assert_eq!(opts(&["--connect=127.0.0.1:7070"]).unwrap().connect.as_deref(), Some("127.0.0.1:7070"));
        assert!(opts(&["--automation-read-root", &d]).unwrap().roots.is_confined());
        assert!(opts(&[&format!("--automation-write-root={d}")]).unwrap().roots.is_confined());
        for bad in [
            vec!["--connect"],
            vec!["--connect", "a", "--connect", "b"],
            vec!["--headless", "--headless"],
            vec!["--headless", "--connect", "a"],
            vec!["--automation-read-root", "/no/such/folder"],
            vec!["--automation-read-root="],
            vec!["--nope"],
            vec!["--headless=yes"],
        ] {
            assert!(opts(&bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn run_options_are_checked() {
        let parse = |args: &[&str]| {
            let v: Vec<String> = args.iter().map(|s| s.to_string()).collect();
            run_options(&v).map(|(p, r)| (p.to_string(), r))
        };
        assert_eq!(parse(&["model.json"]).unwrap(), ("model.json".to_string(), false));
        assert_eq!(parse(&["model.json", "--results"]).unwrap(), ("model.json".to_string(), true));
        assert_eq!(parse(&["--results", "model.json"]).unwrap(), ("model.json".to_string(), true));
        for bad in [vec![], vec!["--results"], vec!["model.json", "--unknown"], vec!["model.json", "--results=true"], vec!["a.json", "b.json"]] {
            let v: Vec<String> = bad.iter().map(|s| s.to_string()).collect();
            assert!(run_options(&v).is_err(), "{bad:?}");
        }
    }
}
