//! What made a result: the build ([`build`], also `app.version`) and, for a solve, the backend, its device and the
//! threads ([`solve`]). It names the program and the backend, never the machine, the user or a path.

use std::sync::OnceLock;

use fieldcraft_model::progress::BackendDiagnostic;
use serde_json::{Value, json};

use crate::{CommandKind, CommandSpec, Result, Session};

pub const VERSION: CommandSpec = CommandSpec {
    id: "app.version",
    label: "Version",
    params: "{} — what this FieldCraft was built from: version, commit (the full hash; null when the build did not record one), modified (whether the sources had changes since that commit; null when unknown), target (the platform triple), profile (`debug` or `release`) and rustc (the compiler). The same fields as a solve.fluid reply's `provenance`, and as `fieldcraft-cli --version --json`",
    form: Some(&[]),
    kind: CommandKind::Session,
    requires: &[],
    run: version,
};

fn version(_: &mut Session, _: &Value) -> Result<Value> {
    Ok(build())
}

/// What the binary was built from, `None` where its build could not tell.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Build {
    /// The commit's full hash.
    pub commit: Option<&'static str>,
    /// Whether the sources had changes since `commit`.
    pub modified: Option<bool>,
    pub target: Option<&'static str>,
    pub profile: Option<&'static str>,
    pub rustc: Option<&'static str>,
}

static BUILD: OnceLock<Build> = OnceLock::new();

/// Say what this binary was built from (the desktop app and `fieldcraft-cli` do when they start). The first one counts.
pub fn register(build: Build) {
    let _ = BUILD.set(build);
}

/// The version and what [`register`] said, null where nothing did.
pub fn build() -> Value {
    let b = BUILD.get().copied().unwrap_or_default();
    json!({
        "version": fieldcraft_update::VERSION,
        "commit": b.commit,
        "modified": b.modified,
        "target": b.target,
        "profile": b.profile,
        "rustc": b.rustc,
    })
}

/// The device a solve ran on.
pub(crate) enum Device<'a> {
    /// The CPU, with this many threads.
    Cpu(usize),
    /// A GPU: what its backend observed while it opened it, else the name the backend gives itself (`gpu: <adapter>`).
    Gpu(Option<&'a BackendDiagnostic>, &'a str),
}

/// A solve's provenance: the build's, and what the solve ran on.
pub(crate) fn solve(device: Device<'_>, checkpoint: Option<[u8; 32]>) -> Value {
    let mut out = build();
    let (backend, gpu, threads) = match device {
        Device::Cpu(threads) => ("cpu", Value::Null, Some(threads)),
        Device::Gpu(seen, name) => {
            let adapter = seen.and_then(|b| b.adapter.as_deref()).unwrap_or_else(|| name.strip_prefix("gpu: ").unwrap_or(name));
            let (api, driver, driver_info) = seen.map_or((&None, &None, &None), |b| (&b.backend, &b.driver, &b.driver_info));
            ("gpu", json!({"adapter": adapter, "api": api, "driver": driver, "driver_info": driver_info}), None)
        }
    };
    out["backend"] = json!(backend);
    out["gpu"] = gpu;
    out["threads"] = json!(threads);
    out["checkpoint_identity"] = json!(checkpoint.map(|id| id.iter().map(|b| format!("{b:02x}")).collect::<String>()));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn app_version_has_every_field() {
        let mut s = Session::default();
        let v = s.execute("app.version", &json!({})).unwrap();
        assert_eq!(v["version"], fieldcraft_update::VERSION);
        for key in ["commit", "modified", "target", "profile", "rustc"] {
            assert!(v.get(key).is_some(), "{key}: {v}");
        }
        assert!(!s.is_dirty());
    }

    #[test]
    fn a_solve_names_what_it_ran_on() {
        let cpu = solve(Device::Cpu(3), Some([0xab; 32]));
        assert_eq!((cpu["backend"].as_str(), cpu["threads"].as_u64(), cpu["gpu"].is_null()), (Some("cpu"), Some(3), true));
        assert_eq!(cpu["checkpoint_identity"], "ab".repeat(32));
        let seen = BackendDiagnostic {
            backend: Some("Vulkan".into()),
            adapter: Some("Adapter".into()),
            driver: Some("driver".into()),
            driver_info: Some("1.2".into()),
            ..BackendDiagnostic::default()
        };
        let gpu = solve(Device::Gpu(Some(&seen), "gpu: Adapter, in-place streaming"), None);
        assert_eq!(gpu["gpu"], json!({"adapter": "Adapter", "api": "Vulkan", "driver": "driver", "driver_info": "1.2"}));
        assert!(gpu["threads"].is_null() && gpu["checkpoint_identity"].is_null());
        // A backend that observed nothing still has its name.
        assert_eq!(solve(Device::Gpu(None, "gpu: Adapter"), None)["gpu"]["adapter"], "Adapter");
    }
}
