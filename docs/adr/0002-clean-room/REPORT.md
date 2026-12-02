# Clean-room report: `ids.rs` and `report.rs`

Written by the clean-room implementer (a separate agent that saw only the brief and its
materials); recorded here as it reported it.

## What was read

Only files inside `<cleanroom>/`: `BRIEF.md`, the files in `inputs/`
(`hut1_5.txt`, `hid1_11.txt` (the text of the PDFs beside them), `usb.ids-3dconnexion-logitech.txt`,
`raw-capture.txt`, and in `solidcraft-space-mouse/`: `README.md`, `Cargo.toml`, `src/lib.rs`,
`src/descriptor.rs`, and the heads of `src/button_set.rs` and `src/buttons.rs`), and the scaffold in
`out/`. Nothing else on this machine was opened, listed or searched. No web search or fetch was
used. No GPL-licensed material was read (the `usb.ids` excerpt is used under BSD-3-Clause, as its
header line 21 states). No other code was read or adapted.

## Facts used, and where they come from

### ids.rs

| Fact | Source |
|---|---|
| `VENDOR_3DCONNEXION = 0x256F` | `usb.ids` excerpt, line 23 (`256f  3Dconnexion`) |
| `VENDOR_LOGITECH = 0x046D` | `usb.ids` excerpt, line 35 (`046d  Logitech, Inc.`) |
| `USAGE_PAGE_GENERIC_DESKTOP = 0x01` | HUT 1.5, usage page table (text line 891, "01 Generic Desktop Page (0x01)"); section 4 heading, p. 32 |
| `USAGE_MULTI_AXIS = 0x08` | HUT 1.5 section 4 usage table (text line 1550, "08 Multi-axis Controller CA 4.1"); description in section 4.1 (text lines 1802–1805: six axes X Y Z Rx Ry Rz, orients objects in 3D space) |
| 3Dconnexion products c62e, c62f, c631, c632, c633, c635, c652 and their names | `usb.ids` excerpt, lines 24–29 and 31 |
| Logitech products c603, c606, c621, c623, c625, c626, c627, c628, c629, c62b and their names (the "3Dconnexion " prefix dropped, as the brief asks) | `usb.ids` excerpt, lines 446 and 448–456 |
| The Universal Receiver (c652) can pair other devices, so it is never opened on an unknown usage | `BRIEF.md` (API docs of `is_known_3d_mouse_of_unknown_usage`); the capture header confirms it carries a SpaceMouse Wireless |
| `UNKNOWN_NAME`, `GENERIC_NAME`, the 64-char limit, control characters removed and trimmed | `BRIEF.md` |

What counts as a 3D mouse is decided by the `usb.ids` name alone. Names containing
SpaceMouse / Spacemouse / Space Mouse / Spaceball / Space Navigator / Space Explorer / Space Pilot /
Space Traveller / "3D Mouse" are 3D mice. "SpaceMouse Wireless Receiver" and "SpaceMouse Pro
Wireless Receiver" are receivers named for one 3D mouse; `is_known_3d_mouse_of_unknown_usage`
treats each as that 3D mouse, since neither is a receiver that pairs other devices.

### report.rs

| Fact | Source |
|---|---|
| A device that uses report ids prefixes every report with a one-byte id | HID 1.11 §6.2.2.7, Report ID item (text lines 2099–2117); §8.1 (lines 3421–3423); §8.2 (lines 3426–3432) |
| One report id is one report structure, so report 1 of a device that also sends report 2 does not carry rotation | HID 1.11 §6.2.2.7 (lines 2101–2109) |
| Multibyte values are little-endian; signed fields are two's complement | HID 1.11 §5.8 (lines 923–932) |
| Axis order X, Y, Z, Rx, Ry, Rz (Generic Desktop 0x30–0x35) | HUT 1.5 section 4 usage table (text lines 1574–1580) |
| Button page usage n is "Button n", counting from 1 | HUT 1.5 section 12, table 12.1 (text lines 4776–4787) |
| Split layout: report 1 = X Y Z, report 2 = Rx Ry Rz, three signed 16-bit values each, numbered reports | SolidCraft `descriptor.rs` lines 92–106 (`impl Default for Layout` and its doc) and the `SPLIT` test descriptor (lines 364–397) |
| Buttons in report 3; bit n = button n + 1, from the first byte after the id | SolidCraft `descriptor.rs` `SPLIT` descriptor (lines 393–396) and its test (lines 497–503); `Report::buttons` doc (lines 110–112) |
| Combined layout: report 1 = X Y Z Rx Ry Rz on 3Dconnexion's wireless devices | SolidCraft `descriptor.rs` line 400 (test descriptor doc). Confirmed by `raw-capture.txt` lines 8–505: every report 1 carries 12 bytes of axis data after the id, and each action moves its own pair of bytes (push right: bytes 1–2, e.g. line 39; push forwards: 3–4; lift: 5–6; tilt forwards: 7–8; tilt right: 9–10, e.g. line 471; twist: 11–12, e.g. line 309) |
| `COMBINED_LEN = 13` | `raw-capture.txt`: report 1 is 13 bytes (id + 6 × 2) |
| `SPLIT_LEN = 7` | id + 3 × 16 bits, from SolidCraft's `Layout::default()` |
| `ID_MOTION = 1`, `ID_ROTATION = 2`, `ID_BUTTONS = 3` | SolidCraft `Layout::default()` (1 and 2) and the `SPLIT` descriptor (3); `raw-capture.txt` lines 8–505 (id 1) and 507–510 (id 3: `03 02`, `03 00`, `03 01`, `03 00` for the two button presses) |
| Report 0x17 exists but is not explained | `raw-capture.txt` lines 506 and 511; decoded as `Report::Ignored(0x17)` |
| HID stacks pad every report of an interface to its longest, with zero bytes | `raw-capture.txt`: every line, of every id, is `len 13`; the button reports (lines 507–510) and report 0x17 (lines 506 and 511) are zero after their first data byte |
| `DEFAULT_FULL_SCALE = 350` | `BRIEF.md` (the project's own measurement: ±350 at the cap's stop). Consistent with the capture, whose largest magnitude is 314 (lines 471–473, `c6 fe` on Ry during the tilt right), and with SolidCraft's `FULL_SCALE = 350` (`descriptor.rs` line 25) |
| `normalise` clamps to ±1.5 and falls back for a non-finite or non-positive full scale | `BRIEF.md` |

### The padding rule

The capture shows every report arriving padded to 13 bytes with zeros. So:

- reports 2 and 3 are read only up to their own layout, and the rest is ignored;
- a report 1 shorter than 13 bytes is a translation (bytes past 7 are ignored);
- a report 1 of 13 bytes or more can't be told apart from a padded translation by its bytes
  alone, so the `Assembler` decides from what the device has already sent. A device that has sent
  a report 2 sends rotation separately (one report id is one report structure, HID 1.11 §6.2.2.7).
  From then on, the bytes of report 1 past the translation are padding and are never read as
  rotation. Before any report 2, a padded translation reads its padding as zero rotation (the
  capture shows padding is zero), which is what a translation-only stream shows anyway.

## Left out, because the materials do not support it

- **CadMouse Wireless (c651), CadMouse Pro Wireless (c654), CadMouse Pro Wireless Left (c657)**:
  their names say mouse, not 3D mouse, so they are left out as the brief asks for mice that are
  not multi-axis controllers.
- **Logitech c605 "3Dconnexion CADman" and c640 "NuLOOQ navigator"**: the materials don't
  establish that they are multi-axis controllers. The names don't say so, and nothing else in
  `inputs/` mentions them. They show as `UNKNOWN_NAME` and aren't opened on an unknown usage
  until a measurement or document says what they are.
- **Report 0x17**: present in the capture, meaning unknown; ignored.
- **Buttons past 32 and per-model button positions**: SolidCraft's `button_set.rs` says the
  SpaceMouse Enterprise's button ids reach 176, and the `Layout::default()` doc says button
  positions differ between models. The fixed format reads at most 4 bytes after the id
  (32 buttons, the brief's cap).
- **Which bit is which physical button** on the captured device: the two presses gave `01` and
  `02`, but the capture header says which came first was not observed. The tests check only
  "bit n = Button page usage n + 1" as HUT and SolidCraft define it, not a physical mapping.
- **Axis signs and orientation in a viewer**: not part of this decoder; the axes are passed
  through as the device reports them.
