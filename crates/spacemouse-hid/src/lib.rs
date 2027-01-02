//! FieldCraft's 3D mouse device layer: finds HID multi-axis controllers (3Dconnexion's SpaceMouse
//! family and any other device that declares the usage), reads them **read-only** on a background
//! thread and turns their reports into plain samples. It knows nothing about cameras or the UI;
//! the motion crate and the camera integration build on it.
//!
//! - [`SpaceMouse::start`] spawns the reader; [`SpaceMouse::poll`] (once per frame, never
//!   blocking) returns the newest [`MotionSample`] (six axes, a button bit mask, a timestamp)
//!   and the queued [`DeviceEvent`]s (connected, disconnected, button edges).
//!   [`SpaceMouse::start_with_notify`] also calls a closure on the reader thread whenever something
//!   new is ready, so an event-driven UI can sleep while the cap rests and wake when it moves.
//! - Hot-plug: with no device the thread re-searches every 1.5 s and the feature is silently
//!   absent; a device that disappears raises [`DeviceEvent::Disconnected`] and the search resumes.
//! - The device sends nothing at rest: use [`MotionSample::axes_at`] so a sample older than
//!   [`REST_TIMEOUT`] reads as zero.
//! - Decoding ([`layout`]): through the device's own HID report descriptor where the platform
//!   provides it (Linux), parsed and decoded by SolidCraft's shared, I/O-free 3D mouse crate
//!   (`solidcraft_ui_kit::space_mouse`);
//!   otherwise (Windows, macOS: `async-hid` 0.5.3 exposes no descriptor) through 3Dconnexion's
//!   fixed report format, [`parse_report`] and [`Assembler`]. Both are pure and tested with crafted
//!   byte buffers, both layouts, buttons and hostile input. [`DeviceSummary::layout`] says which.
//! - [`driver`]: on macOS the 3Dconnexion driver holds the device while it runs; then the samples
//!   come from the driver, through the same reader.
//! - Calibration: [`SpaceMouse::set_calibration`] is the per-device hook for a [`Calibration`]
//!   (raw axes onto 3Dconnexion's canonical ones, rest and dead zone measured); no wizard here.
//!
//! Matching is by HID usage page 0x01 / usage 0x08 (Multi-axis Controller), any vendor, never by
//! product id ([`ids`]). HID access is `async-hid` (MIT, pure Rust); the choice, the `unsafe`
//! inside that crate and the read-only open mode are recorded in `docs/adr/0002-spacemouse-hid.md`,
//! and the use of SolidCraft's shared 3D mouse crate through the UI kit (the maintainer's decision on
//! tangency-labs/fieldcraft#1143) in `docs/adr/0001-libraries.md`. Where
//! the fixed report format comes from is in [`report`]; nothing here is taken from 3Dconnexion's
//! SDK or driver, and no GPL-licensed source was used.
//!
//! Native only: on `wasm32` the crate is empty.
#![cfg(not(target_arch = "wasm32"))]
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

pub mod driver;
mod hid;
pub mod ids;
pub mod layout;
mod monitor;
pub mod report;

pub use layout::{ButtonChange, Decoded, Decoder, LayoutSource};
pub use monitor::{DeviceEvent, DeviceSummary, MAX_CALIBRATIONS, MotionSample, Polled, REST_TIMEOUT, SpaceMouse};
pub use report::{AXES, Assembler, ParseError, Report, Update, normalise, parse_report};
/// The calibration types of [`SpaceMouse::set_calibration`], from SolidCraft's shared 3D mouse
/// crate (`solidcraft_ui_kit::space_mouse`).
pub use solidcraft_ui_kit::space_mouse::{AxisCalibration, Calibration, Kind as CalibrationKind};
/// What each measured device's buttons are called and do by default (`buttons::printed`,
/// `buttons::defaults`), and a set of button numbers past 32 ([`ButtonSet`]), from
/// `solidcraft_ui_kit::space_mouse`: the button settings above reach them through this crate. The button
/// events of [`DeviceEvent::Buttons`] carry buttons 1 to 32 (bit n = button n + 1), as far as both
/// decoders read; the SpaceMouse Enterprise's keys past 32 come in reports neither decodes.
pub use solidcraft_ui_kit::space_mouse::{ButtonSet, buttons};
