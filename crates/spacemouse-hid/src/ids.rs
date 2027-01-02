//! Which HID interfaces are 3D mice, and what to call them.
//!
//! Sources (and nothing else):
//! - USB-IF *HID Usage Tables* 1.5 (`hut1_5.pdf`): the Generic Desktop page is usage page 0x01
//!   (table 3.1 and section 4, p. 32), and its usage 0x08 is the Multi-axis Controller, "an input
//!   device used to orient eyepoints and or objects in 3 dimensional space", typically with six
//!   axes X, Y, Z, Rx, Ry, Rz (section 4, table of usages and section 4.1, Application Usages).
//! - The USB ID Repository (`usb.ids`, version 2026.11.25), vendors 0x256F (3Dconnexion) and 0x046D
//!   (Logitech, Inc.), used under BSD-3-Clause: the vendor ids, the product ids and the names in
//!   [`product_name`]'s table. Logitech's entries for 3Dconnexion devices carry a "3Dconnexion "
//!   prefix there, which the table drops.
//!
//! The table holds only the products whose `usb.ids` name says they are a 3D mouse (SpaceMouse,
//! Spaceball, Space Navigator, "3D Mouse", ...) and the receivers named for them. Products whose
//! name does not establish that they are a multi-axis controller are left out: the CadMouse
//! models (named a mouse, not a 3D mouse), the CADman and the NuLOOQ navigator.

/// 3Dconnexion's USB vendor id (`usb.ids`: `256f  3Dconnexion`).
pub const VENDOR_3DCONNEXION: u16 = 0x256F;
/// Logitech's USB vendor id (`usb.ids`: `046d  Logitech, Inc.`), under which `usb.ids` lists
/// 3Dconnexion's earlier devices.
pub const VENDOR_LOGITECH: u16 = 0x046D;
/// HID usage page Generic Desktop (HID Usage Tables 1.5, table 3.1: page 0x01).
pub const USAGE_PAGE_GENERIC_DESKTOP: u16 = 0x01;
/// HID usage Multi-axis Controller on the Generic Desktop page (HID Usage Tables 1.5, section 4:
/// usage 0x08, type CA).
pub const USAGE_MULTI_AXIS: u16 = 0x08;
/// Shown for a 3Dconnexion-class device the table does not list and that gives no name itself.
pub const UNKNOWN_NAME: &str = "3Dconnexion device";
/// Shown for another vendor's multi-axis controller without a usable product string.
pub const GENERIC_NAME: &str = "3D mouse";

/// The longest product string [`display_name`] shows, in characters.
const MAX_NAME_CHARS: usize = 64;

/// What a listed product is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// A 3D mouse, cabled or the device itself.
    Mouse,
    /// A receiver named for one 3D mouse (`usb.ids`: "SpaceMouse Wireless Receiver", ...).
    Receiver,
    /// A receiver that can pair other devices too: the Universal Receiver.
    Universal,
}

/// (vendor, product, name, kind), from the `usb.ids` excerpt.
const PRODUCTS: &[(u16, u16, &str, Kind)] = &[
    (VENDOR_3DCONNEXION, 0xC62E, "SpaceMouse Wireless (cabled)", Kind::Mouse),
    (VENDOR_3DCONNEXION, 0xC62F, "SpaceMouse Wireless Receiver", Kind::Receiver),
    (VENDOR_3DCONNEXION, 0xC631, "SpaceMouse Pro Wireless (cabled)", Kind::Mouse),
    (VENDOR_3DCONNEXION, 0xC632, "SpaceMouse Pro Wireless Receiver", Kind::Receiver),
    (VENDOR_3DCONNEXION, 0xC633, "SpaceMouse Enterprise", Kind::Mouse),
    (VENDOR_3DCONNEXION, 0xC635, "SpaceMouse Compact", Kind::Mouse),
    (VENDOR_3DCONNEXION, 0xC652, "Universal Receiver", Kind::Universal),
    (VENDOR_LOGITECH, 0xC603, "Spacemouse Plus XT", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC606, "Spacemouse Classic", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC621, "Spaceball 5000", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC623, "Space Traveller 3D Mouse", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC625, "Space Pilot 3D Mouse", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC626, "Space Navigator 3D Mouse", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC627, "Space Explorer 3D Mouse", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC628, "Space Navigator for Notebooks", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC629, "SpacePilot Pro 3D Mouse", Kind::Mouse),
    (VENDOR_LOGITECH, 0xC62B, "Space Mouse Pro", Kind::Mouse),
];

fn lookup(vendor_id: u16, product_id: u16) -> Option<(&'static str, Kind)> {
    PRODUCTS.iter().find(|(vendor, product, _, _)| *vendor == vendor_id && *product == product_id).map(|(_, _, name, kind)| (*name, *kind))
}

fn is_3dconnexion_class(vendor_id: u16) -> bool {
    vendor_id == VENDOR_3DCONNEXION || vendor_id == VENDOR_LOGITECH
}

/// Whether an interface is a HID Multi-axis Controller (any vendor).
pub fn is_multi_axis_controller(usage_page: u16, usage: u16) -> bool {
    usage_page == USAGE_PAGE_GENERIC_DESKTOP && usage == USAGE_MULTI_AXIS
}

/// Whether a multi-axis controller is 3Dconnexion-class: 3Dconnexion's vendor id, or Logitech's
/// under which `usb.ids` lists 3Dconnexion's devices.
pub fn is_motion_controller(vendor_id: u16, usage_page: u16, usage: u16) -> bool {
    is_3dconnexion_class(vendor_id) && is_multi_axis_controller(usage_page, usage)
}

/// Whether an interface whose usage could not be read (page and usage both 0) is still a 3D mouse
/// to open: only a product the table lists as a 3D mouse; never a receiver that can pair other
/// devices (the Universal Receiver), never an unlisted product, another vendor, or a known usage.
///
/// A receiver named for one 3D mouse ("SpaceMouse Wireless Receiver") counts as that 3D mouse.
pub fn is_known_3d_mouse_of_unknown_usage(vendor_id: u16, product_id: u16, usage_page: u16, usage: u16) -> bool {
    usage_page == 0
        && usage == 0
        && is_3dconnexion_class(vendor_id)
        && matches!(lookup(vendor_id, product_id), Some((_, Kind::Mouse | Kind::Receiver)))
}

/// The name to show: the table's, else the device's own product string (control characters
/// removed, trimmed, at most 64 chars), else UNKNOWN_NAME for 3Dconnexion-class vendors and
/// GENERIC_NAME for the others.
pub fn display_name(vendor_id: u16, product_id: u16, product_string: &str) -> String {
    if let Some((name, _)) = lookup(vendor_id, product_id) {
        return name.to_string();
    }
    let cleaned: String = product_string.chars().filter(|c| !c.is_control()).collect();
    let shortened: String = cleaned.trim().chars().take(MAX_NAME_CHARS).collect();
    let shortened = shortened.trim_end();
    match shortened {
        "" if is_3dconnexion_class(vendor_id) => UNKNOWN_NAME.to_string(),
        "" => GENERIC_NAME.to_string(),
        name => name.to_string(),
    }
}

/// The table's name for a (vendor, product), or UNKNOWN_NAME.
pub fn product_name(vendor_id: u16, product_id: u16) -> &'static str {
    lookup(vendor_id, product_id).map_or(UNKNOWN_NAME, |(name, _)| name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_unlisted_device_has_the_name_it_gives() {
        assert_eq!(display_name(VENDOR_3DCONNEXION, 0xC635, "other"), "SpaceMouse Compact", "the table comes first");
        assert_eq!(display_name(VENDOR_3DCONNEXION, 0xC63A, " SpaceMouse Wireless BT\0"), "SpaceMouse Wireless BT");
        assert_eq!(display_name(VENDOR_3DCONNEXION, 0xC63A, ""), UNKNOWN_NAME);
        assert_eq!(display_name(0x1234, 1, "\n"), GENERIC_NAME);
    }
}
