//! What this binary was built from, recorded by the build script (`build.rs`): `None` where the build could not tell.
//!
//! It is a crate of its own, used by the binaries alone, because it is built again after every commit: they hand it to
//! the engine when they start (`fieldcraft_engine::provenance::register`), and the engine is not.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

/// The commit's full hash.
pub const COMMIT: Option<&str> = option_env!("FIELDCRAFT_BUILD_INFO_COMMIT");

/// The target triple.
pub const TARGET: Option<&str> = option_env!("FIELDCRAFT_BUILD_INFO_TARGET");

/// `debug` or `release`: which of the two the build's profile inherits from.
pub const PROFILE: Option<&str> = option_env!("FIELDCRAFT_BUILD_INFO_PROFILE");

/// The compiler, as `rustc --version` names it.
pub const RUSTC: Option<&str> = option_env!("FIELDCRAFT_BUILD_INFO_RUSTC");

/// Whether the sources differed from [`COMMIT`]; `None` when a packager named the commit without saying.
pub fn modified() -> Option<bool> {
    option_env!("FIELDCRAFT_BUILD_INFO_MODIFIED").map(|m| m == "true")
}
