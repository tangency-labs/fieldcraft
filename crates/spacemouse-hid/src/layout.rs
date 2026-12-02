//! Turning a device's input reports into samples: through its HID report descriptor when the
//! operating system gives it to us, through 3Dconnexion's fixed report format ([`crate::report`])
//! when it doesn't.
//!
//! The descriptor path is SolidCraft's shared 3D mouse crate, `solidcraft-space-mouse`, reached
//! through the UI kit as `solidcraft_ui_kit::space_mouse` (MIT OR Apache-2.0; no I/O, no
//! dependencies; written from the USB HID 1.11 specification, section 6.2.2, and the HID Usage
//! Tables): [`Descriptor::parse`] finds the six motion axes and the buttons of a Generic Desktop
//! Multi-axis Controller, wherever its maker put them, and [`Layout::decode`] reads each report
//! with that layout, axes scaled to ±[`FULL_SCALE`] (3Dconnexion's own ±350 counts, which the
//! motion crate is tuned for). With the layout known up front there is nothing to guess: a device
//! whose axes span two reports is paired from its first report, so the padding question of the
//! fixed path (ADR 0002) cannot arise.
//!
//! Where the descriptor comes from (ADR 0002, "Report descriptors"): Linux exposes it in sysfs
//! beside the hidraw node and it is read there; Windows gives user mode no raw descriptor (only the
//! HID class driver's preparsed data) and `async-hid` 0.5.3 exposes none on any platform, so on
//! Windows and macOS every device is read through the fixed format ([`LayoutSource::Fixed`]).
//!
//! Pairing on the descriptor path follows the fixed path's rule (`report::Assembler`), for any
//! number of motion reports: a sample is emitted once every report that carries axes has arrived
//! since the last one, or when one of them arrives again before the others (a device that only
//! sends what changed), never as a mix of a new half with a stale one.

use solidcraft_ui_kit::space_mouse::{Descriptor, FULL_SCALE, Layout};

use crate::report::{AXES, Assembler, ParseError, Update};

/// How a device's reports are being read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LayoutSource {
    /// Through the device's own report descriptor.
    Descriptor,
    /// Through 3Dconnexion's fixed report format: the descriptor could not be read, or did not
    /// describe a multi-axis controller with motion axes.
    #[default]
    Fixed,
}

impl LayoutSource {
    /// A short lower-case word for logs and diagnostics.
    pub fn label(self) -> &'static str {
        match self {
            LayoutSource::Descriptor => "descriptor",
            LayoutSource::Fixed => "fixed",
        }
    }
}

/// A change of the pressed buttons.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ButtonChange {
    /// The pressed buttons, bit n = button n + 1 (HID button usage n + 1).
    pub state: u32,
    /// The bits that differ from the previous state.
    pub changed: u32,
}

/// What one report changed. A descriptor may put axes and buttons in the same report, so both
/// can be set at once.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Decoded {
    /// A new complete motion sample: translation x, y, z then rotation x, y, z, ±350 at full scale.
    pub motion: Option<[i16; AXES]>,
    /// The buttons changed.
    pub buttons: Option<ButtonChange>,
}

/// Turns one device's reports into samples and button changes.
#[derive(Debug, Clone)]
pub struct Decoder {
    kind: Kind,
}

#[derive(Debug, Clone)]
enum Kind {
    /// Boxed: a layout holds 38 fields, the fixed assembler a few bytes.
    Described(Box<Described>),
    Fixed(Assembler),
}

impl Decoder {
    /// A decoder for 3Dconnexion's fixed report format (combined or split motion reports, id 3
    /// buttons), for a device whose descriptor can't be read.
    pub fn fixed() -> Self {
        Self { kind: Kind::Fixed(Assembler::new()) }
    }

    /// A decoder from a report descriptor, or None when it doesn't describe a Multi-axis
    /// Controller with at least one motion axis (then [`Self::fixed`] or nothing applies). Hostile
    /// bytes never panic: the parser is bounded and yields less information instead.
    pub fn from_descriptor(descriptor: &[u8]) -> Option<Self> {
        let parsed = Descriptor::parse(descriptor);
        if !parsed.is_multi_axis_controller() {
            return None;
        }
        parsed.layout().map(|layout| Self { kind: Kind::Described(Box::new(Described::new(layout))) })
    }

    /// The descriptor's decoder when there is a usable descriptor, else the fixed one.
    pub fn new(descriptor: Option<&[u8]>) -> Self {
        descriptor.and_then(Self::from_descriptor).unwrap_or_else(Self::fixed)
    }

    /// How this decoder reads the device.
    pub fn source(&self) -> LayoutSource {
        match self.kind {
            Kind::Described(_) => LayoutSource::Descriptor,
            Kind::Fixed(_) => LayoutSource::Fixed,
        }
    }

    /// Feeds one raw input report (report id first when the device numbers its reports). An
    /// error is a malformed report on the fixed path; the descriptor path drops a report that
    /// doesn't fit the layout silently, as the layout says it can't be read.
    pub fn feed(&mut self, bytes: &[u8]) -> Result<Decoded, ParseError> {
        match &mut self.kind {
            Kind::Described(d) => Ok(d.feed(bytes)),
            Kind::Fixed(a) => Ok(match a.feed(bytes)? {
                Some(Update::Motion(axes)) => Decoded { motion: Some(axes), buttons: None },
                Some(Update::Buttons { state, changed }) => Decoded { motion: None, buttons: Some(ButtonChange { state, changed }) },
                None => Decoded::default(),
            }),
        }
    }

    /// The pressed buttons.
    pub fn buttons(&self) -> u32 {
        match &self.kind {
            Kind::Described(d) => d.buttons,
            Kind::Fixed(a) => a.buttons(),
        }
    }
}

/// The descriptor's full scale is the fixed path's: both read ±350 at full deflection, so the
/// motion crate sees the same numbers whichever path a device takes.
const _: () = assert!(FULL_SCALE == 350);

/// The descriptor path's state.
#[derive(Debug, Clone)]
struct Described {
    layout: Layout,
    /// The report ids that carry axes, each once (six axes: at most six).
    motion_ids: Vec<u8>,
    /// Which of `motion_ids` arrived since the last emitted sample, by index.
    seen: Vec<bool>,
    axes: [i16; AXES],
    buttons: u32,
}

impl Described {
    fn new(layout: Layout) -> Self {
        let mut motion_ids: Vec<u8> = Vec::with_capacity(AXES);
        for field in layout.axes.iter().flatten() {
            if !motion_ids.contains(&field.report_id) {
                motion_ids.push(field.report_id);
            }
        }
        let seen = vec![false; motion_ids.len()];
        Self { layout, motion_ids, seen, axes: [0; AXES], buttons: 0 }
    }

    fn feed(&mut self, bytes: &[u8]) -> Decoded {
        let Some(report) = self.layout.decode(bytes) else { return Decoded::default() };
        let mut decoded = Decoded::default();
        // The report id: the first byte when the device numbers its reports (decode has checked
        // there is one), else 0.
        let id = if self.layout.numbered { bytes.first().copied().unwrap_or(0) } else { 0 };
        if let Some(bits) = report.buttons {
            // A report carries only the buttons it owns: the others keep their state, so a
            // button held in one report is not released by a press in another.
            let owned = self.button_mask(id);
            let state = (self.buttons & !owned) | (bits & owned);
            let changed = state ^ self.buttons;
            self.buttons = state;
            if changed != 0 {
                decoded.buttons = Some(ButtonChange { state, changed });
            }
        }
        if report.axes.iter().any(Option::is_some) {
            for (axis, value) in self.axes.iter_mut().zip(report.axes) {
                if let Some(value) = value {
                    *axis = value;
                }
            }
            if self.arrived(id) {
                decoded.motion = Some(self.axes);
            }
        }
        decoded
    }

    /// The button bits report `id` carries (bit n = button n + 1).
    fn button_mask(&self, id: u8) -> u32 {
        self.layout
            .buttons
            .iter()
            .enumerate()
            .filter(|(_, field)| field.is_some_and(|f| f.report_id == id))
            .fold(0, |mask, (bit, _)| mask | 1_u32.checked_shl(u32::try_from(bit).unwrap_or(u32::MAX)).unwrap_or(0))
    }

    /// Marks motion report `id` as arrived; true when a sample is due.
    fn arrived(&mut self, id: u8) -> bool {
        let Some(index) = self.motion_ids.iter().position(|m| *m == id) else { return false };
        let Some(seen) = self.seen.get_mut(index) else { return false };
        if std::mem::replace(seen, true) {
            // The same report again before its partners: emit, the others carried over.
            return true;
        }
        if self.seen.iter().all(|s| *s) {
            self.seen.iter_mut().for_each(|s| *s = false);
            return true;
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Report 1 = X Y Z, report 2 = Rx Ry Rz, each three signed 16-bit values (±350), report 3 =
    /// 15 buttons and a padding bit: 3Dconnexion's split layout, written from the HID 1.11 item
    /// encoding (section 6.2.2.2).
    const SPLIT: &[u8] = &[
        0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, // generic desktop, multi-axis controller, application
        0xA1, 0x00, 0x85, 0x01, // physical, report id 1
        0x16, 0xA2, 0xFE, 0x26, 0x5E, 0x01, // logical -350..350
        0x09, 0x30, 0x09, 0x31, 0x09, 0x32, 0x75, 0x10, 0x95, 0x03, 0x81, 0x06, 0xC0, // X Y Z
        0xA1, 0x00, 0x85, 0x02, // physical, report id 2
        0x09, 0x33, 0x09, 0x34, 0x09, 0x35, 0x75, 0x10, 0x95, 0x03, 0x81, 0x06, 0xC0, // Rx Ry Rz
        0xA1, 0x02, 0x85, 0x03, // logical, report id 3
        0x05, 0x09, 0x19, 0x01, 0x29, 0x0F, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x0F, 0x81, 0x02, // buttons 1-15
        0x95, 0x01, 0x81, 0x03, // padding bit
        0xC0, 0xC0,
    ];

    /// Report 1 = X Y Z Rx Ry Rz (newer devices and the Universal Receiver of the reference traces), same buttons.
    const COMBINED: &[u8] = &[
        0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, //
        0xA1, 0x00, 0x85, 0x01, 0x16, 0xA2, 0xFE, 0x26, 0x5E, 0x01, //
        0x09, 0x30, 0x09, 0x31, 0x09, 0x32, 0x09, 0x33, 0x09, 0x34, 0x09, 0x35, 0x75, 0x10, 0x95, 0x06, 0x81, 0x02, 0xC0, //
        0xA1, 0x02, 0x85, 0x03, 0x05, 0x09, 0x19, 0x01, 0x29, 0x0F, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x0F, 0x81, 0x02, //
        0x95, 0x01, 0x81, 0x03, 0xC0, 0xC0,
    ];

    /// An unnumbered homemade controller: two buttons, then six signed 8-bit axes (-127..127) in
    /// one report.
    const HOMEMADE: &[u8] = &[
        0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, //
        0x05, 0x09, 0x19, 0x01, 0x29, 0x02, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x02, 0x81, 0x02, // 2 buttons
        0x95, 0x06, 0x81, 0x03, // 6 padding bits
        0x05, 0x01, 0x15, 0x81, 0x25, 0x7F, 0x09, 0x30, 0x09, 0x31, 0x09, 0x32, 0x09, 0x33, 0x09, 0x34, 0x09, 0x35, //
        0x75, 0x08, 0x95, 0x06, 0x81, 0x02, 0xC0,
    ];

    /// The combined axes, with buttons 1-8 in report 3 and buttons 9-16 in report 4.
    const BUTTONS_IN_TWO_REPORTS: &[u8] = &[
        0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, //
        0xA1, 0x00, 0x85, 0x01, 0x16, 0xA2, 0xFE, 0x26, 0x5E, 0x01, //
        0x09, 0x30, 0x09, 0x31, 0x09, 0x32, 0x09, 0x33, 0x09, 0x34, 0x09, 0x35, 0x75, 0x10, 0x95, 0x06, 0x81, 0x02, 0xC0, //
        0xA1, 0x02, 0x85, 0x03, 0x05, 0x09, 0x19, 0x01, 0x29, 0x08, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x08, 0x81, 0x02, 0xC0, //
        0xA1, 0x02, 0x85, 0x04, 0x05, 0x09, 0x19, 0x09, 0x29, 0x10, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x08, 0x81, 0x02, 0xC0, //
        0xC0,
    ];

    fn report(id: u8, values: &[i16]) -> Vec<u8> {
        let mut bytes = vec![id];
        for v in values {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        bytes
    }

    fn motion(d: &mut Decoder, bytes: &[u8]) -> Option<[i16; AXES]> {
        d.feed(bytes).ok().and_then(|r| r.motion)
    }

    #[test]
    fn combined_descriptor_reads_six_axes_per_report() {
        let mut d = Decoder::from_descriptor(COMBINED).unwrap();
        assert_eq!(d.source(), LayoutSource::Descriptor);
        assert_eq!(motion(&mut d, &report(1, &[1, -2, 300, -250, 350, -350])), Some([1, -2, 300, -250, 350, -350]));
        // Padding after the declared fields (a stack that pads to the largest report) is ignored.
        let mut padded = report(1, &[5, 6, 7, 8, 9, 10]);
        padded.extend_from_slice(&[0xFF; 20]);
        assert_eq!(motion(&mut d, &padded), Some([5, 6, 7, 8, 9, 10]));
    }

    #[test]
    fn split_descriptor_pairs_halves_from_the_first_report() {
        let mut d = Decoder::from_descriptor(SPLIT).unwrap();
        // Known split from the start: the first translation waits for its rotation.
        assert_eq!(motion(&mut d, &report(1, &[1, 2, 3])), None);
        assert_eq!(motion(&mut d, &report(2, &[4, 5, 6])), Some([1, 2, 3, 4, 5, 6]));
        // Either order pairs up.
        assert_eq!(motion(&mut d, &report(2, &[7, 7, 7])), None);
        assert_eq!(motion(&mut d, &report(1, &[8, 8, 8])), Some([8, 8, 8, 7, 7, 7]));
        // A repeated half is emitted with the other carried over, so motion never stalls.
        assert_eq!(motion(&mut d, &report(1, &[9, 9, 9])), None);
        assert_eq!(motion(&mut d, &report(1, &[1, 1, 1])), Some([1, 1, 1, 7, 7, 7]));
        assert_eq!(motion(&mut d, &report(2, &[2, 2, 2])), Some([1, 1, 1, 2, 2, 2]));
    }

    #[test]
    fn a_split_translation_padded_to_thirteen_bytes_is_never_rotation() {
        // The fixed path's known limitation (ADR 0002) cannot happen with a descriptor.
        let mut d = Decoder::from_descriptor(SPLIT).unwrap();
        let mut padded = report(1, &[1, 2, 3]);
        padded.resize(13, 0xFF);
        assert_eq!(motion(&mut d, &padded), None);
        assert_eq!(motion(&mut d, &report(2, &[0, 0, 0])), Some([1, 2, 3, 0, 0, 0]));
    }

    #[test]
    fn buttons_are_reported_as_changes() {
        let mut d = Decoder::from_descriptor(SPLIT).unwrap();
        assert_eq!(d.feed(&[3, 0, 0]).unwrap(), Decoded::default());
        assert_eq!(d.feed(&[3, 0x01, 0]).unwrap().buttons, Some(ButtonChange { state: 1, changed: 1 }));
        assert_eq!(d.feed(&[3, 0x01, 0]).unwrap(), Decoded::default());
        assert_eq!(d.feed(&[3, 0x03, 0x40]).unwrap().buttons, Some(ButtonChange { state: 0x4003, changed: 0x4002 }));
        // The padding bit (bit 15) is not a button.
        assert_eq!(d.feed(&[3, 0x00, 0x80]).unwrap().buttons, Some(ButtonChange { state: 0, changed: 0x4003 }));
        assert_eq!(d.buttons(), 0);
    }

    #[test]
    fn a_report_changes_only_the_buttons_it_carries() {
        let mut d = Decoder::from_descriptor(BUTTONS_IN_TWO_REPORTS).unwrap();
        assert_eq!(d.source(), LayoutSource::Descriptor);
        assert_eq!(d.feed(&[3, 0x01]).unwrap().buttons, Some(ButtonChange { state: 0x0001, changed: 0x0001 }));
        // Button 10 pressed in report 4 while button 1 (report 3) is still held: no false release.
        assert_eq!(d.feed(&[4, 0x02]).unwrap().buttons, Some(ButtonChange { state: 0x0201, changed: 0x0200 }));
        assert_eq!(d.feed(&[3, 0x00]).unwrap().buttons, Some(ButtonChange { state: 0x0200, changed: 0x0001 }));
        assert_eq!(d.buttons(), 0x0200);
    }

    #[test]
    fn a_homemade_controller_sends_buttons_and_axes_together() {
        let mut d = Decoder::from_descriptor(HOMEMADE).unwrap();
        // Unnumbered: no id byte. Buttons 1 and 2 down, X at +127 (full scale), Rz at -127.
        let r = d.feed(&[0b11, 127, 0, 0, 0, 0, 0x81]).unwrap();
        assert_eq!(r.buttons, Some(ButtonChange { state: 0b11, changed: 0b11 }));
        assert_eq!(r.motion, Some([350, 0, 0, 0, 0, -350]));
    }

    #[test]
    fn reports_the_layout_cannot_read_are_dropped() {
        let mut d = Decoder::from_descriptor(SPLIT).unwrap();
        for bytes in [&[][..], &[1], &[1, 0, 0, 0], &[2, 1, 2, 3, 4, 5], &[3], &[0x17, 1, 2, 3], &[0xFF; 13]] {
            assert_eq!(d.feed(bytes).unwrap(), Decoded::default(), "{bytes:?}");
        }
    }

    #[test]
    fn descriptors_without_motion_axes_fall_back_to_the_fixed_format() {
        // A keyboard (usage 0x06), a multi-axis controller with only buttons, nothing, garbage.
        let keyboard = [0x05, 0x01, 0x09, 0x06, 0xA1, 0x01, 0x05, 0x07, 0x19, 0xE0, 0x29, 0xE7, 0x75, 0x01, 0x95, 0x08, 0x81, 0x02, 0xC0];
        let buttons_only = [0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, 0x05, 0x09, 0x19, 0x01, 0x29, 0x08, 0x75, 0x01, 0x95, 0x08, 0x81, 0x02, 0xC0];
        for descriptor in [&keyboard[..], &buttons_only, &[], &[0xFF; 64]] {
            assert!(Decoder::from_descriptor(descriptor).is_none());
            assert_eq!(Decoder::new(Some(descriptor)).source(), LayoutSource::Fixed);
        }
        assert_eq!(Decoder::new(None).source(), LayoutSource::Fixed);
        assert_eq!(Decoder::new(Some(SPLIT)).source(), LayoutSource::Descriptor);
    }

    #[test]
    fn the_fixed_decoder_is_the_fixed_assembler() {
        let mut d = Decoder::fixed();
        assert_eq!(motion(&mut d, &report(1, &[1, 2, 3, 4, 5, 6])), Some([1, 2, 3, 4, 5, 6]));
        assert_eq!(d.feed(&[3, 1, 0]).unwrap().buttons, Some(ButtonChange { state: 1, changed: 1 }));
        assert!(d.feed(&[1]).is_err());
    }

    #[test]
    fn hostile_descriptors_and_reports_never_panic() {
        // Every prefix of the real layouts, then a deterministic pseudo-random sweep (xorshift)
        // of descriptors, each fed random reports.
        for descriptor in [SPLIT, COMBINED, HOMEMADE] {
            for n in 0..=descriptor.len() {
                let mut d = Decoder::new(descriptor.get(..n));
                let _ = d.feed(&report(1, &[1, 2, 3, 4, 5, 6]));
            }
        }
        let mut s = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..2000 {
            let len = (next() % 200) as usize;
            let mut descriptor: Vec<u8> = (0..len).map(|_| next() as u8).collect();
            // Half of them open as a multi-axis controller, so the field walk is exercised too.
            if next() % 2 == 0 {
                descriptor.splice(0..0, [0x05, 0x01, 0x09, 0x08, 0xA1, 0x01]);
            }
            let mut d = Decoder::new(Some(&descriptor));
            for _ in 0..8 {
                let len = (next() % 70) as usize;
                let bytes: Vec<u8> = (0..len).map(|_| next() as u8).collect();
                let _ = d.feed(&bytes);
            }
        }
    }
}
