# ADR 0002: Reading 3Dconnexion devices over HID

Status: accepted (2026-11-25), as part of tangency-labs/fieldcraft#1143.

## Context

FieldCraft's navigation gets 3D-mouse support (SpaceMouse and its relatives). The device layer
(`crates/spacemouse-hid`, package `fieldcraft-spacemouse-hid`) must read the device's HID reports
without 3Dconnexion's driver or SDK, without writing to the device, and without disturbing the
vendor driver when it is running. Everything it links must be permissively licensed and pass
`deny.toml`, and the crate may contain no `unsafe` (`unsafe_code = "forbid"`, AGENTS.md).

## Decision

**HID access: `async-hid` 0.5 (MIT)**, driven from a plain background thread with
`futures-lite`'s `block_on`, so no async runtime joins the application.

- Pure Rust, no C library: Win32 (`CreateFileW`, overlapped reads), hidraw (Linux) and
  IOHIDManager (macOS) backends. The alternative, `hidapi` (MIT/BSD wrapper of a C library built
  by a `-sys` crate), needs a C toolchain in every build and release job, which sits badly with
  "Rust only"; `hidapi-rs` also opens devices read-write by default.
- **Read-only open.** The layer only calls `Device::open_readable`. On Windows that is
  `CreateFileW` with read access only and `FILE_SHARE_READ | FILE_SHARE_WRITE`, so the 3Dconnexion
  driver keeps its own handle and each reader gets its own copy of the reports. The layer never opens a writer or a feature handle:
  the internal `Port` trait has a `read` and nothing else, so no code path can send an output or
  feature report, and the reader tests use a double of that same shape.
- **`async-hid` contains `unsafe`.** It is the platform FFI (Win32 and Core Foundation calls,
  overlapped I/O buffers, raw handles marked `Send`/`Sync`, ioctl on hidraw); about 90 `unsafe`
  sites in 0.5.3, all in `src/backend/*`. FieldCraft's own crate still carries
  `#![forbid(unsafe_code)]`; the unsafe is the dependency's, as it is in `std`, `wgpu` and the
  other platform crates already in the tree, and is confined to the native, desktop-only build.
  Cost if this is wrong: a bug in that FFI could crash the reader thread's process; mitigation
  below. Revisit if a safe, permissive alternative appears.
- **Crash containment.** The reader runs on its own thread; its errors (enumeration, open, read)
  are logged and turn into a `Disconnected` event with a re-search, never a panic; the parser is
  total (tested on every prefix, all ids and lengths, and a pseudo-random sweep).
- **Match by usage, not product id.** Usage page 0x01 / usage 0x08 (Multi-axis Controller), any
  vendor; a device with that usage needs no listed product id. Product ids name the device:
  unknown 3Dconnexion ids work as "3Dconnexion device", another vendor's device shows its own
  product string. One exception: an interface whose usage the platform could not read (page and
  usage both 0) is opened only when it is a 3Dconnexion-class product the id table lists as a 3D
  mouse, or a receiver named for one 3D mouse (such as `256F:C62F`, the SpaceMouse Wireless
  receiver). An unlisted product, another vendor, the Universal Receiver (which can pair keyboards
  and other devices) and any interface with a known non-3D-mouse usage, such as a receiver's
  keyboard interface, are not (`ids::is_known_3d_mouse_of_unknown_usage`).
- **Native only.** The dependencies sit under `cfg(not(target_arch = "wasm32"))` and the crate
  body is `#![cfg(not(target_arch = "wasm32"))]`: on wasm32 it compiles to an empty crate.
  `cargo xtask layers` registers it at L7: it reaches SolidCraft's shared 3D mouse crate through
  the UI kit, which brings egui and wgpu with it, so it sits with the UI; `ui-egui` uses it through
  a same-layer ordering (`INTRA_LAYER_ORDER`).

## Licence and advisory check

`cargo deny --locked check --warn unmaintained advisories bans licenses sources` (cargo-deny
0.20.2, the version CI installs), run on this branch: `advisories ok, bans ok, licenses ok, sources ok`. The only warnings are two yanked
crates already in the lock file and unrelated to this change (`async-executor` 1.14.0 and
`clipboard-win` 5.4.1, through the UI stack).

Licences of the crates this change adds to `Cargo.lock`: `async-hid` MIT; `futures-lite`,
`fastrand`, `parking`, `pin-project-lite`, `futures-core`, `futures-io`, `static_assertions`,
`atomic-waker`, `crossbeam-queue` MIT OR Apache-2.0 (the last two also appear on other
platforms' lock entries); the `windows`, `windows-*` family (Microsoft) MIT OR Apache-2.0; `nix`
0.29 (MIT, the hidraw backend's system calls on Linux). All are on the allow list; no exception or
`deny.toml` change was needed.

## Consequences

- One new native-only crate and an `xtask` layer-table row. The device's `unsafe` is a
  dependency's, reviewed here once.
- Hot-plug is a re-search every 1.5 s while no device is open (simple and independent of the
  backend's watch API); a lost device is noticed by the failed read.
- The layer reports raw counts and a timestamp; scaling (`normalise`), dead zone, curves and
  smoothing belong to the motion crate, and mapping to the camera.
- Held buttons are released on disconnect: a `Buttons { state: 0, .. }` event precedes
  `Disconnected` whenever a button was down, so no action stays stuck.
- A sample is stale once it is `REST_TIMEOUT` (120 ms) old or older.
- `normalise` and `RawAxes::from_counts` share one rule: an unusable full scale falls back to the
  default of 350 counts (measured in the reference traces), never to zero.

## The fixed report format, written clean-room

The fallback decoder for 3Dconnexion's fixed report format (`crates/spacemouse-hid/src/report.rs`)
and the device id table (`crates/spacemouse-hid/src/ids.rs`) were written clean-room on
2026-12-02. A first draft had come from earlier research that cited GPL-licensed sources, so both
files were deleted and rewritten from scratch by a separate agent that never saw the earlier
code or research. It was given only these materials, and its brief and its own report of what it
used are kept in [`0002-clean-room/`](0002-clean-room/):

- the USB-IF *Device Class Definition for HID* 1.11 and *HID Usage Tables* 1.5;
- the 3Dconnexion and Logitech entries of the USB ID Repository (`usb.ids`, 2026.11.25), used
  under the BSD-3-Clause licence it is offered under;
- SolidCraft's `solidcraft-space-mouse` crate (MIT), its calibration module left out;
- a raw capture of a SpaceMouse Wireless on a Universal Receiver (256F:C652), made with this
  crate's `raw` example on Windows 11 (`crates/spacemouse-hid/examples/raw.rs`), and the measured
  full scale of 350 counts from the reference traces.

What came out: combined reports (report 1, 13 bytes, X Y Z Rx Ry Rz as signed 16-bit
little-endian values, from the capture and SolidCraft's test descriptors) and split reports
(report 1 X Y Z and report 2 Rx Ry Rz, 7 bytes each, from SolidCraft's `Layout::default()`);
buttons in report 3, bit n = button n + 1 (the capture, SolidCraft, the Button page); every other
report id ignored (the capture's report 0x17 included). Split halves are merged into one sample
when the pair is complete; a half that repeats before its partner is emitted with the other half
carried over.

**Padding.** In the capture every report of every id arrives 13 bytes long, zero after its
content. So bytes past a report's own layout are padding: reports 2 and 3 are read only up to
their layout, and once a report 2 has shown that the device sends rotation separately (one report
id is one report structure, HID 1.11 section 6.2.2.7) every report 1 is read as translation only.
Before the first report 2, a padded translation reads its zero padding as zero rotation, which is
what a translation-only stream shows anyway. The test `padding_is_never_read_as_rotation`
(`crates/spacemouse-hid/tests/fixed_format.rs`) checks it. Padding with other byte values was not
observed and is not handled specially.

## Report descriptors and SolidCraft's shared 3D mouse crate

Status: built 2026-11-26; accepted on tangency-labs/fieldcraft#1143 (ADR
0001, "3D mouse input"). The crate is SolidCraft's `solidcraft-space-mouse`, reached through the
UI kit as `solidcraft_ui_kit::space_mouse` (SolidCraft v0.51.2 on), written `space_mouse::` below.

- **Descriptor first.** When the device's HID report descriptor can be read, the layer parses it
  with `space_mouse::Descriptor::parse` and decodes every report with
  `Layout::decode` (`crates/spacemouse-hid/src/layout.rs`): the descriptor says which report and
  which bits carry each axis and button, so combined, split and homemade layouts (all six axes in
  one report, buttons first, 8-bit axes) need no guessing, and axes arrive scaled to ±350, the
  range the motion crate is tuned for. A split layout is known from the descriptor, so the first
  translation already waits for its rotation and no padding has to be recognised.
  Pairing follows the fixed path's rule for any number of motion reports.
- **Where descriptors come from.** Linux: the read-only sysfs file `device/report_descriptor`
  beside the hidraw node that `async-hid` names (at most 4096 bytes, the kernel's own cap).
  Windows: user mode has no API for the raw descriptor (the HID class driver hands out only its
  preparsed data), and `async-hid` 0.5.3 exposes the descriptor on no platform; macOS would need
  IOKit's descriptor property, which `async-hid` 0.5.3 doesn't expose either. **So on Windows and
  macOS every device is still read through the fixed 3Dconnexion format** (`report.rs`, kept as
  the fallback), and `DeviceSummary::layout` / the `dump` example say which path a device took.
  A later `async-hid` that exposes descriptors, or a preparsed-data reader, would switch Windows
  over without touching anything above the decoder. **The fixed-format fallback can go once the
  reader exposes report descriptors on every desktop platform** (the maintainer's decision on
  tangency-labs/fieldcraft#1201: keep it until then; hidapi stays rejected, above).
- **Any vendor's multi-axis controller is opened.** Without a descriptor, a non-3Dconnexion
  device is read with 3Dconnexion's format (what homemade devices that work with 3DxWare emulate)
  and the reader logs that it is doing so; a device that sends something else reads as wrong
  motion until a descriptor is available for it, never as a crash (the decoder is total).
- **Calibration hook.** `SpaceMouse::set_calibration(vendor, product, Option<Calibration>)` stores
  a per-device `space_mouse::Calibration` (at most 16 devices, oldest dropped) that the
  reader applies to each sample before anyone sees it; an unusable calibration
  (`Calibration::is_usable`) is refused. There is no wizard yet; saved settings and a later
  calibration UI use this hook.
- **Buttons.** On the descriptor path bit n of the button mask is HID button usage n + 1 (the
  button's own number), which is also the raw bit position on the fixed path for 3Dconnexion's
  contiguous button fields. Button numbers past 32 (the SpaceMouse Enterprise's) are not in the
  mask; `space_mouse::ButtonSet` covers them for the device buttons.

## Addendum: the driver on macOS

Status: proposed 2027-01-02 on tangency-labs/fieldcraft#2414.

On macOS the driver's helper opens the device exclusively while it runs, so `async-hid` cannot open
it and the reader finds nothing. The driver passes the cap and the buttons on to the programs that
register with it. The reader therefore has a second source (`crates/spacemouse-hid/src/driver.rs`):

- **The client is SolidCraft's `solidcraft-3dx-client`** (ADR 0001). It loads
  `/Library/Frameworks/3DconnexionClient.framework`, which the driver installs, at run time.
  Nothing links against it, nothing of 3Dconnexion is bundled, and the declarations are
  SolidCraft's own. The SDK stays rejected (below). The `unsafe` for the calls is the client's.
- **One reader for both.** What the driver sends becomes reports in the fixed format, so
  calibration, button edges, disconnects and stopping work as for a device that is read directly.
  While the driver has a device the HID device is not read, so a push never counts twice.
- **Without the driver nothing changes**: the client reports that it is not installed, and the
  device is read directly.
- **When it registers.** With the first reader that starts, so not while the 3D mouse is switched
  off in the settings. It leaves the driver when the program ends. The client can start once per
  process, so switching the 3D mouse off later stops the reader and keeps the registration.
- **Signing.** The framework is signed by 3Dconnexion, and the hardened runtime loads only our own
  libraries. The app has the entitlement `com.apple.security.cs.disable-library-validation` for it.
- **Which device it is** the driver does not say. It is taken from the HID devices that are
  listed; with several 3D mice attached the buttons have the general defaults.

## Addendum: the driver's per-application profile

On Windows 3DxWare runs its own Menu and Fit on the buttons FieldCraft also reads, because it has
no profile for `fieldcraft.exe` until the user makes one. The user does that in the driver's own
window (docs/manual/3d-mouse.md, "The 3Dconnexion driver and the buttons");
`view.spacemouse.driver.status` reads the profile that window saves and Settings › 3D Mouse shows
whether the buttons are left to FieldCraft.

- **What is read: one file of the user's own configuration, nothing of the driver's.** The
  status opens only `fieldcraft.xml` in the user's per-user driver folder
  (`%APPDATA%\3Dconnexion\3DxWare\Cfg`), the profile the driver saves for FieldCraft when the user
  changes FieldCraft's buttons in the driver's window. It reads no other file there (no other
  application's profile), nothing of the driver's installation, program files, registry or
  running process, and never writes, creates or restarts anything.

- **FieldCraft writes nothing into another vendor's configuration folder.** A command that wrote
  the profile for the user was proposed and declined by the maintainer (owner decision on
  tangency-labs/fieldcraft#1201, 2026-12-01); the manual steps are the shipped behaviour. The
  status only reads, capped at 1 MB. The command itself is registered like any other, so tests,
  scripts and `--control` runs can call it, but only the desktop app's normal startup opts in to
  the installed folder (`use_installed_driver_folder`). Everywhere else it reads the folder
  `FIELDCRAFT_3DXWARE_CFG_DIR` names (how its tests run it), or reports no driver.
- **The profile format is undocumented.** What the status looks for (the executable's name and the
  buttons set to Disabled) was learned from such a user profile, saved by the driver after
  changing the buttons for FieldCraft in its window. Nothing depends on a driver version staying the same: a profile
  the status does not understand reads as "the driver also handles the buttons", never a crash.
- **The 3Dconnexion SDK was rejected for licence reasons.** Its licence is personal,
  non-transferable and non-sublicensable and has a clause against competing products, which
  cannot be a FieldCraft dependency (AGENTS.md: permissive dependencies only). The SDK was not
  used, read or referenced.
