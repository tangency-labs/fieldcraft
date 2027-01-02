//! Black-box tests of the id table and the fixed report format. Reports marked "capture" are lines
//! of `raw-capture.txt` (a SpaceMouse Wireless through a Universal Receiver, 256F:C652).

use fieldcraft_spacemouse_hid::ids::*;
use fieldcraft_spacemouse_hid::report::*;
use fieldcraft_spacemouse_hid::{AXES, Assembler, ParseError, Report, Update, normalise, parse_report};

fn hex(line: &str) -> Vec<u8> {
    line.split_whitespace().map(|byte| u8::from_str_radix(byte, 16).unwrap()).collect()
}

/// Capture line 39: a report 1 during the push to the right.
const CAPTURE_PUSH_RIGHT: &str = "01 c3 00 e3 ff 24 00 00 00 bf ff 15 00";
/// Capture line 309: a report 1 during the twist (Rz).
const CAPTURE_TWIST: &str = "01 09 00 00 00 00 00 00 00 c2 ff 08 ff";
/// Capture line 471: a report 1 during the tilt to the right (Ry), the capture's largest value.
const CAPTURE_TILT_RIGHT: &str = "01 06 00 f6 ff 38 00 00 00 c6 fe 16 00";
/// Capture: the button presses and releases, in order, and the unexplained report 0x17.
const CAPTURE_BUTTONS: [&str; 4] = [
    "03 02 00 00 00 00 00 00 00 00 00 00 00",
    "03 00 00 00 00 00 00 00 00 00 00 00 00",
    "03 01 00 00 00 00 00 00 00 00 00 00 00",
    "03 00 00 00 00 00 00 00 00 00 00 00 00",
];
const CAPTURE_0X17: &str = "17 50 00 00 00 00 00 00 00 00 00 00 00";

fn translation(t: [i16; 3]) -> Vec<u8> {
    let mut bytes = vec![ID_MOTION];
    t.iter().for_each(|v| bytes.extend_from_slice(&v.to_le_bytes()));
    bytes
}

fn rotation(r: [i16; 3]) -> Vec<u8> {
    let mut bytes = vec![ID_ROTATION];
    r.iter().for_each(|v| bytes.extend_from_slice(&v.to_le_bytes()));
    bytes
}

fn padded(mut bytes: Vec<u8>) -> Vec<u8> {
    bytes.resize(COMBINED_LEN, 0);
    bytes
}

// ---- ids ----

#[test]
fn ids_come_from_the_materials() {
    assert_eq!(VENDOR_3DCONNEXION, 0x256F);
    assert_eq!(VENDOR_LOGITECH, 0x046D);
    assert_eq!(USAGE_PAGE_GENERIC_DESKTOP, 0x01);
    assert_eq!(USAGE_MULTI_AXIS, 0x08);
}

#[test]
fn multi_axis_controllers_of_any_vendor_and_3dconnexion_class_ones() {
    assert!(is_multi_axis_controller(0x01, 0x08));
    assert!(!is_multi_axis_controller(0x01, 0x02)); // a mouse
    assert!(!is_multi_axis_controller(0x00, 0x08));
    assert!(is_motion_controller(VENDOR_3DCONNEXION, 0x01, 0x08));
    assert!(is_motion_controller(VENDOR_LOGITECH, 0x01, 0x08));
    assert!(!is_motion_controller(0x1234, 0x01, 0x08));
    assert!(!is_motion_controller(VENDOR_3DCONNEXION, 0x01, 0x02));
}

#[test]
fn unknown_usage_opens_only_listed_3d_mice() {
    assert!(is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC635, 0, 0)); // SpaceMouse Compact
    assert!(is_known_3d_mouse_of_unknown_usage(VENDOR_LOGITECH, 0xC626, 0, 0)); // Space Navigator
    assert!(is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC62F, 0, 0)); // its own receiver
    // The Universal Receiver can pair other devices.
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC652, 0, 0));
    // CadMouse: not a multi-axis controller, not in the table.
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC651, 0, 0));
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xFFFF, 0, 0));
    // Logitech's own products and other vendors.
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_LOGITECH, 0xC52B, 0, 0));
    assert!(!is_known_3d_mouse_of_unknown_usage(0x256E, 0xC635, 0, 0));
    // A usage that was read is decided by the usage, not here.
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC635, 0x01, 0x08));
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC635, 0x01, 0x00));
    assert!(!is_known_3d_mouse_of_unknown_usage(VENDOR_3DCONNEXION, 0xC635, 0x00, 0x08));
}

#[test]
fn product_names_follow_usb_ids() {
    assert_eq!(product_name(VENDOR_3DCONNEXION, 0xC62E), "SpaceMouse Wireless (cabled)");
    assert_eq!(product_name(VENDOR_3DCONNEXION, 0xC633), "SpaceMouse Enterprise");
    assert_eq!(product_name(VENDOR_3DCONNEXION, 0xC652), "Universal Receiver");
    // Logitech's entries lose their "3Dconnexion " prefix.
    assert_eq!(product_name(VENDOR_LOGITECH, 0xC62B), "Space Mouse Pro");
    assert_eq!(product_name(VENDOR_LOGITECH, 0xC629), "SpacePilot Pro 3D Mouse");
    // Left out: not multi-axis controllers, or not established as such.
    assert_eq!(product_name(VENDOR_3DCONNEXION, 0xC654), UNKNOWN_NAME);
    assert_eq!(product_name(VENDOR_LOGITECH, 0xC52B), UNKNOWN_NAME);
    assert_eq!(product_name(0x1234, 0xC62E), UNKNOWN_NAME);
}

#[test]
fn display_names() {
    assert_eq!(display_name(VENDOR_3DCONNEXION, 0xC635, "ignored"), "SpaceMouse Compact");
    assert_eq!(display_name(VENDOR_3DCONNEXION, 0x0001, "Whatever"), "Whatever");
    assert_eq!(display_name(VENDOR_3DCONNEXION, 0x0001, ""), UNKNOWN_NAME);
    assert_eq!(display_name(0x1234, 0x0001, "  My\u{7}Stick\n "), "MyStick");
    assert_eq!(display_name(0x1234, 0x0001, " \t\r\n"), GENERIC_NAME);
    assert_eq!(display_name(0x1234, 0x0001, ""), GENERIC_NAME);
    let long = "é".repeat(200);
    assert_eq!(display_name(0x1234, 0x0001, &long).chars().count(), 64);
}

// ---- parse_report ----

#[test]
fn lengths_follow_the_layouts() {
    assert_eq!(AXES, 6);
    assert_eq!(COMBINED_LEN, 13);
    assert_eq!(SPLIT_LEN, 7);
    assert_eq!((ID_MOTION, ID_ROTATION, ID_BUTTONS), (1, 2, 3));
}

#[test]
fn capture_motion_reports_carry_six_little_endian_axes() {
    assert_eq!(parse_report(&hex(CAPTURE_PUSH_RIGHT)), Ok(Report::Motion([0xC3, -29, 0x24, 0, -65, 0x15])));
    assert_eq!(parse_report(&hex(CAPTURE_TWIST)), Ok(Report::Motion([9, 0, 0, 0, -62, -248])));
    assert_eq!(parse_report(&hex(CAPTURE_TILT_RIGHT)), Ok(Report::Motion([6, -10, 0x38, 0, -314, 0x16])));
}

#[test]
fn capture_buttons_and_other_reports() {
    let states: Vec<_> = CAPTURE_BUTTONS.iter().map(|line| parse_report(&hex(line))).collect();
    assert_eq!(states, [Ok(Report::Buttons(2)), Ok(Report::Buttons(0)), Ok(Report::Buttons(1)), Ok(Report::Buttons(0))]);
    assert_eq!(parse_report(&hex(CAPTURE_0X17)), Ok(Report::Ignored(0x17)));
}

#[test]
fn split_reports() {
    assert_eq!(parse_report(&translation([1, -2, 300])), Ok(Report::Translation([1, -2, 300])));
    assert_eq!(parse_report(&rotation([-350, 0, 350])), Ok(Report::Rotation([-350, 0, 350])));
    // Padding after a rotation is ignored.
    assert_eq!(parse_report(&padded(rotation([4, 5, 6]))), Ok(Report::Rotation([4, 5, 6])));
    // A translation padded short of a combined report is still a translation.
    let mut long = translation([7, 8, 9]);
    long.extend([0xAA; 5]);
    assert_eq!(parse_report(&long), Ok(Report::Translation([7, 8, 9])));
}

#[test]
fn buttons_up_to_32_bits() {
    assert_eq!(parse_report(&[ID_BUTTONS, 0x01]), Ok(Report::Buttons(1)));
    assert_eq!(parse_report(&[ID_BUTTONS, 0x01, 0x40]), Ok(Report::Buttons(1 | 1 << 14)));
    assert_eq!(parse_report(&[ID_BUTTONS, 0xFF, 0xFF, 0xFF, 0x80, 0xFF, 0xFF]), Ok(Report::Buttons(0x80FF_FFFF)));
}

#[test]
fn errors() {
    assert_eq!(parse_report(&[]), Err(ParseError::Empty));
    assert!(matches!(parse_report(&[ID_MOTION, 1, 2, 3, 4, 5]), Err(ParseError::TooShort { id: 1, len: 6, .. })));
    assert!(matches!(parse_report(&[ID_ROTATION]), Err(ParseError::TooShort { id: 2, .. })));
    assert!(matches!(parse_report(&[ID_BUTTONS]), Err(ParseError::TooShort { id: 3, .. })));
    assert_eq!(parse_report(&[0]), Ok(Report::Ignored(0)));
    assert_eq!(parse_report(&[0xFF]), Ok(Report::Ignored(0xFF)));
    let error: Box<dyn std::error::Error> = Box::new(ParseError::Empty);
    assert!(!error.to_string().is_empty());
    assert!(!ParseError::TooShort { id: 1, len: 2, needed: 7 }.to_string().is_empty());
}

#[test]
fn every_input_is_total() {
    let mut assembler = Assembler::new();
    for id in 0..=u8::MAX {
        for len in 0..=40 {
            let bytes: Vec<u8> = std::iter::once(id).chain((0..len).map(|i| (i * 37 + usize::from(id)) as u8)).collect();
            for end in 0..=bytes.len() {
                let _ = parse_report(&bytes[..end]);
                let _ = assembler.feed(&bytes[..end]);
            }
        }
    }
}

// ---- Assembler ----

#[test]
fn combined_reports_give_samples_at_once() {
    let mut a = Assembler::new();
    assert_eq!(a.feed(&hex(CAPTURE_PUSH_RIGHT)), Ok(Some(Update::Motion([0xC3, -29, 0x24, 0, -65, 0x15]))));
    assert_eq!(a.feed(&hex(CAPTURE_TWIST)), Ok(Some(Update::Motion([9, 0, 0, 0, -62, -248]))));
    assert_eq!(a.feed(&hex(CAPTURE_0X17)), Ok(None));
    assert!(a.feed(&[]).is_err());
}

#[test]
fn split_halves_merge_into_one_sample() {
    let mut a = Assembler::new();
    // Translation-only before any rotation report: it moves at once.
    assert_eq!(a.feed(&translation([1, 2, 3])), Ok(Some(Update::Motion([1, 2, 3, 0, 0, 0]))));
    // A rotation report: split from now on; it waits for its translation.
    assert_eq!(a.feed(&rotation([4, 5, 6])), Ok(None));
    assert_eq!(a.feed(&translation([7, 8, 9])), Ok(Some(Update::Motion([7, 8, 9, 4, 5, 6]))));
    // Translation first, then rotation.
    assert_eq!(a.feed(&translation([10, 11, 12])), Ok(None));
    assert_eq!(a.feed(&rotation([13, 14, 15])), Ok(Some(Update::Motion([10, 11, 12, 13, 14, 15]))));
}

#[test]
fn a_repeated_half_is_emitted_with_the_other_carried_over() {
    let mut a = Assembler::new();
    assert_eq!(a.feed(&rotation([1, 1, 1])), Ok(None));
    assert_eq!(a.feed(&translation([2, 2, 2])), Ok(Some(Update::Motion([2, 2, 2, 1, 1, 1]))));
    assert_eq!(a.feed(&translation([3, 3, 3])), Ok(None));
    // Translation again before its rotation: the last rotation is carried over.
    assert_eq!(a.feed(&translation([4, 4, 4])), Ok(Some(Update::Motion([4, 4, 4, 1, 1, 1]))));
    // Its partner arrives: never mixed with the stale translation [3, 3, 3].
    assert_eq!(a.feed(&rotation([5, 5, 5])), Ok(Some(Update::Motion([4, 4, 4, 5, 5, 5]))));
    // Same for rotation.
    assert_eq!(a.feed(&rotation([6, 6, 6])), Ok(None));
    assert_eq!(a.feed(&rotation([7, 7, 7])), Ok(Some(Update::Motion([4, 4, 4, 7, 7, 7]))));
    assert_eq!(a.feed(&translation([8, 8, 8])), Ok(Some(Update::Motion([8, 8, 8, 7, 7, 7]))));
}

#[test]
fn padding_is_never_read_as_rotation() {
    let mut a = Assembler::new();
    // A split device behind a stack that pads every report to 13 bytes. Before any rotation the
    // zero padding reads as zero rotation.
    assert_eq!(a.feed(&padded(translation([1, 2, 3]))), Ok(Some(Update::Motion([1, 2, 3, 0, 0, 0]))));
    assert_eq!(a.feed(&padded(rotation([4, 5, 6]))), Ok(None));
    // Now report 1's bytes past the translation are padding, even if they are not zero.
    let mut t = translation([7, 8, 9]);
    t.extend([0xAA; 6]);
    assert_eq!(t.len(), COMBINED_LEN);
    assert_eq!(a.feed(&t), Ok(Some(Update::Motion([7, 8, 9, 4, 5, 6]))));
    assert_eq!(a.apply(Report::Motion([1, 1, 1, 9, 9, 9])), None);
    assert_eq!(a.feed(&padded(rotation([2, 2, 2]))), Ok(Some(Update::Motion([1, 1, 1, 2, 2, 2]))));
}

#[test]
fn buttons_give_edges_only() {
    let mut a = Assembler::new();
    let updates: Vec<_> = CAPTURE_BUTTONS.iter().map(|line| a.feed(&hex(line))).collect();
    assert_eq!(
        updates,
        [
            Ok(Some(Update::Buttons { state: 2, changed: 2 })),
            Ok(Some(Update::Buttons { state: 0, changed: 2 })),
            Ok(Some(Update::Buttons { state: 1, changed: 1 })),
            Ok(Some(Update::Buttons { state: 0, changed: 1 })),
        ]
    );
    assert_eq!(a.feed(&[ID_BUTTONS, 0]), Ok(None));
    assert_eq!(a.apply(Report::Buttons(0b101)), Some(Update::Buttons { state: 0b101, changed: 0b101 }));
    assert_eq!(a.buttons(), 0b101);
    assert_eq!(a.apply(Report::Buttons(0b101)), None);
    assert_eq!(a.apply(Report::Buttons(0b110)), Some(Update::Buttons { state: 0b110, changed: 0b011 }));
    assert_eq!(a.apply(Report::Buttons(u32::MAX)), Some(Update::Buttons { state: u32::MAX, changed: !0b110 }));
}

// ---- normalise ----

#[test]
fn normalise_scales_and_clamps() {
    assert_eq!(DEFAULT_FULL_SCALE, 350.0);
    let axes: [i16; AXES] = [350, -350, 175, 0, i16::MAX, i16::MIN];
    assert_eq!(normalise(&axes, 350.0), [1.0, -1.0, 0.5, 0.0, 1.5, -1.5]);
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.0] {
        assert_eq!(normalise(&axes, bad), normalise(&axes, DEFAULT_FULL_SCALE));
    }
    for tiny in [f64::MIN_POSITIVE, 5e-324] {
        let out = normalise(&axes, tiny);
        assert!(out.iter().all(|v| v.is_finite() && v.abs() <= 1.5));
        assert_eq!(out[3], 0.0);
    }
}
