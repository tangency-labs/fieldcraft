# Clean-room brief: the 3D mouse id table and fixed-format report decoder

*Recorded as given to the implementer; only the machine-specific directory names are replaced by `<cleanroom>`.*

You are writing two source files of the Rust crate `fieldcraft-spacemouse-hid` (part of FieldCraft,
an open-source, MIT/Apache-2.0 CAE application) and their tests, **from scratch**, using **only**
the materials in `inputs/` and the facts in this brief. Do not search the web, do not read any
other code (no other repository, no crate source in `~/.cargo`, nothing else on this machine), and
in particular never read GPL-licensed material (the Linux kernel, Blender, libspnav/spacenavd,
CloudCompare, ...). If something you need is not in `inputs/` or this brief, do not guess it:
leave the feature out and say so in the file's docs and in your final report.

## Materials (inputs/)

- `hut1_5.pdf`: USB-IF *HID Usage Tables* 1.5 (usage pages and usages).
- `hid1_11.pdf`: USB-IF *Device Class Definition for HID* 1.11 (report structure, report ids).
- `usb.ids-3dconnexion-logitech.txt`: excerpt of the USB ID Repository (`usb.ids`, version
  2026.11.25), vendors 0x256F (3Dconnexion) and 0x046D (Logitech). Licence: GPL-2.0-or-later OR
  BSD-3-Clause; FieldCraft uses it under BSD-3-Clause.
- `solidcraft-space-mouse/`: SolidCraft's space-mouse crate (MIT; `LICENSE-MIT`), which FieldCraft
  depends on through `solidcraft_ui_kit::space_mouse`. Its docs and code may be used.
- A measured fact from the project's own recordings of the same device (not in `inputs/`): pushed
  to its stop, the cap reaches ±350 counts on every axis. Use it for `DEFAULT_FULL_SCALE`.
- `raw-capture.txt`: raw input reports captured from a real device (a SpaceMouse Wireless through
  a 3Dconnexion Universal Receiver, 256F:C652) with FieldCraft's own `raw` example (read-only
  open): one line per report, `id <id> len <length>: <hex bytes>`, with the actions performed.

## What to write

Write into `out/`:

1. `ids.rs` — the public API below, with doc comments citing the materials used.
2. `report.rs` — the public API below, with doc comments citing the materials used.
3. `tests.rs` — black-box tests of both (they will become an integration test file of the crate,
   so they use only the public API via `fieldcraft_spacemouse_hid::{...}` and
   `fieldcraft_spacemouse_hid::ids::*`, `fieldcraft_spacemouse_hid::report::*`).
4. `REPORT.md` — what you derived from which material (page/section or line), anything you left
   out because the materials don't support it, and a statement that you used nothing else.

Rules of the codebase: Rust 2024; **no panics** in non-test code (no `unwrap`, `expect`,
`panic!`, indexing that can fail: use `get()`), no `unsafe`; every function is total over any
input bytes; inputs are hostile (any length, any id, any values).

## Required public API (names and types are fixed; behaviour as described)

### ids.rs

```rust
pub const VENDOR_3DCONNEXION: u16;
pub const VENDOR_LOGITECH: u16;
pub const USAGE_PAGE_GENERIC_DESKTOP: u16;
pub const USAGE_MULTI_AXIS: u16;
pub const UNKNOWN_NAME: &str = "3Dconnexion device";
pub const GENERIC_NAME: &str = "3D mouse";
/// Whether an interface is a HID Multi-axis Controller (any vendor).
pub fn is_multi_axis_controller(usage_page: u16, usage: u16) -> bool;
/// Whether a multi-axis controller is 3Dconnexion-class: 3Dconnexion's vendor id, or Logitech's
/// under which `usb.ids` lists 3Dconnexion's devices.
pub fn is_motion_controller(vendor_id: u16, usage_page: u16, usage: u16) -> bool;
/// Whether an interface whose usage could not be read (page and usage both 0) is still a 3D mouse
/// to open: only a product the table lists as a 3D mouse; never a receiver that can pair other
/// devices (the Universal Receiver), never an unlisted product, another vendor, or a known usage.
pub fn is_known_3d_mouse_of_unknown_usage(vendor_id: u16, product_id: u16, usage_page: u16, usage: u16) -> bool;
/// The name to show: the table's for 3Dconnexion-class vendors (UNKNOWN_NAME when unlisted), else
/// the device's own product string (control characters removed, trimmed, at most 64 chars), else
/// GENERIC_NAME.
pub fn display_name(vendor_id: u16, product_id: u16, product_string: &str) -> String;
/// The table's name for a (vendor, product), or UNKNOWN_NAME.
pub fn product_name(vendor_id: u16, product_id: u16) -> &'static str;
```

The product table lists only the 3D mice (multi-axis controllers) and the receivers for them that
the `usb.ids` excerpt names, with the names it gives (for Logitech's entries without their
"3Dconnexion " prefix). Mice that are not multi-axis controllers are left out.

### report.rs — 3Dconnexion's fixed report format

This decoder is the fallback for platforms that give no report descriptor (Windows and macOS).
Derive the report layout from `raw-capture.txt` (the device's real reports), the HID 1.11
specification (report ids: when a device uses them, the first byte of each input report is the
report id) and the HID Usage Tables (the axes X, Y, Z, Rx, Ry, Rz of the Generic Desktop page; the
Button page), and SolidCraft's crate, whose `Layout::default()` documents how 3Dconnexion devices
that send translation and rotation in separate reports lay them out. Support each layout these
materials establish, and only those.

```rust
pub const AXES: usize = 6; // tx, ty, tz, rx, ry, rz
pub const ID_MOTION: u8;   // report id carrying translation (and, combined, rotation)
pub const ID_ROTATION: u8; // report id carrying rotation when sent separately
pub const ID_BUTTONS: u8;  // report id carrying the buttons
pub const COMBINED_LEN: usize; // length, id included, of a report with all six axes
pub const SPLIT_LEN: usize;    // length, id included, of a three-axis report
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Report { Motion([i16; AXES]), Translation([i16; 3]), Rotation([i16; 3]), Buttons(u32), Ignored(u8) }
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParseError { /* at least: empty input, and a known report too short to read */ }
// ParseError implements std::fmt::Display and std::error::Error.
pub fn parse_report(bytes: &[u8]) -> Result<Report, ParseError>;
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Update { Motion([i16; AXES]), Buttons { state: u32, changed: u32 } }
/// Turns a stream of reports into samples and button edges. Required behaviour:
/// - a sample is emitted for a report carrying all six axes;
/// - when translation and rotation arrive in separate reports, they are merged into one sample
///   emitted when both halves of a pair have arrived (never a mix of a new half with a stale one);
///   a half that repeats before its partner arrives is emitted with the other half carried over;
/// - a translation-only stream (before any rotation report was ever seen) still moves;
/// - some HID stacks pad every input report of an interface to its longest report: the decoder
///   must not read padding as axis values (state how it tells them apart, from the materials);
/// - button reports give `Update::Buttons` only when the state changes: bit n of `state` is
///   button n + 1 (HID Button page usage n + 1), `changed` the bits that differ; at most 32.
#[derive(Debug, Clone, Default)]
pub struct Assembler { /* private */ }
impl Assembler {
    pub fn new() -> Self;
    pub fn feed(&mut self, bytes: &[u8]) -> Result<Option<Update>, ParseError>; // parse + apply
    pub fn apply(&mut self, report: Report) -> Option<Update>;
    pub fn buttons(&self) -> u32;
}
/// Counts a firm push reaches on the captured device (from the capture); the fallback full scale.
pub const DEFAULT_FULL_SCALE: f64;
/// Each axis divided by `full_scale` and clamped to [-1.5, 1.5]; a full_scale that is not a finite
/// positive number falls back to DEFAULT_FULL_SCALE (never divides by zero, never NaN).
pub fn normalise(axes: &[i16; AXES], full_scale: f64) -> [f64; AXES];
```

You may add private helpers and public items beyond these if the materials call for them.

## Where to work

Work only inside this directory (`<cleanroom>/`). `out/` is a stand-alone Cargo
crate scaffold named `fieldcraft-spacemouse-hid` (no dependencies; `src/lib.rs` declares the two
modules and the re-exports): write `out/src/ids.rs`, `out/src/report.rs` and
`out/tests/fixed_format.rs`, plus `out/REPORT.md`. Build and test with
`cd <cleanroom>/out && CARGO_TARGET_DIR=<cleanroom>/target cargo test`
and `cargo clippy --all-targets -- -D warnings` (same target dir), and `cargo fmt` (use
`max_width = 140` if you add a rustfmt.toml). Everything must pass. The PDFs' text is in `inputs/hut1_5.txt` and `inputs/hid1_11.txt` (extracted from the PDFs
beside them); read nothing outside this directory.
