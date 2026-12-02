//! 3Dconnexion's fixed input report format, for platforms that give no report descriptor (Windows
//! and macOS).
//!
//! Sources (and nothing else):
//! - HID 1.11 (`hid1_11.pdf`), section 6.2.2.7 (Report ID item) and section 8.1/8.2: when a device
//!   uses report ids, every report starts with a one-byte report id; section 5.8: multibyte values
//!   are little-endian, and fields whose logical minimum is negative are two's complement.
//! - HID Usage Tables 1.5 (`hut1_5.pdf`), section 4: the six axes X, Y, Z, Rx, Ry, Rz (Generic
//!   Desktop 0x30..0x35) of a Multi-axis Controller; section 12: Button page usage n is button n.
//! - SolidCraft's `solidcraft-space-mouse` (MIT), `Layout::default()` in `descriptor.rs`: devices
//!   that send translation and rotation separately put X Y Z in report 1 and Rx Ry Rz in report 2,
//!   three signed 16-bit values each; its test descriptors give report 3 for the buttons and
//!   "Report 1 = X Y Z Rx Ry Rz" for 3Dconnexion's wireless devices.
//! - `raw-capture.txt` (a SpaceMouse Wireless through a Universal Receiver, 256F:C652): report 1
//!   carries all six axes as signed 16-bit little-endian values in bytes 1..13; report 3 carries
//!   the buttons (button presses gave `03 01` and `03 02`, release `03 00`); every report, of any
//!   id, arrives 13 bytes long with zero bytes after its content (report 3 and report 0x17).
//!
//! # Layouts
//! - **Combined**: report [`ID_MOTION`], [`COMBINED_LEN`] bytes: id, X, Y, Z, Rx, Ry, Rz (capture).
//! - **Split**: report [`ID_MOTION`] with X, Y, Z and report [`ID_ROTATION`] with Rx, Ry, Rz,
//!   [`SPLIT_LEN`] bytes each (SolidCraft's `Layout::default()`).
//! - **Buttons**: report [`ID_BUTTONS`], one bit per button from the first byte after the id, at
//!   most 32 (capture; SolidCraft's test descriptor).
//!
//! Any other report id is [`Report::Ignored`] (the capture's report 0x17 carries something the
//! materials do not explain).
//!
//! # Padding
//! The capture shows the HID stack padding every report to the interface's longest (13 bytes),
//! with zero bytes. So bytes past a report's own layout are padding, never data:
//! - report [`ID_ROTATION`] and [`ID_BUTTONS`] are read up to their own length and the rest is
//!   ignored;
//! - report [`ID_MOTION`] is a translation when shorter than [`COMBINED_LEN`]; when it is
//!   [`COMBINED_LEN`] or longer, [`parse_report`] cannot tell a combined report from a padded
//!   translation, so [`Assembler`] decides: once it has seen a [`ID_ROTATION`] report, the device
//!   sends rotation separately (one report id is one report structure, HID 1.11 section 6.2.2.7),
//!   and every later report 1 is read as translation only, its bytes past [`SPLIT_LEN`] being
//!   padding. Before that, a padded translation reads its zero padding as zero rotation, which is
//!   what a translation-only stream should show anyway.

use std::fmt;

/// Axes in a sample: tx, ty, tz, rx, ry, rz (HUT 1.5 section 4: X, Y, Z, Rx, Ry, Rz).
pub const AXES: usize = 6;
/// Report id carrying translation (and, combined, rotation).
pub const ID_MOTION: u8 = 0x01;
/// Report id carrying rotation when sent separately.
pub const ID_ROTATION: u8 = 0x02;
/// Report id carrying the buttons.
pub const ID_BUTTONS: u8 = 0x03;
/// Length, id included, of a report with all six axes: 1 + 6 x 2 bytes.
pub const COMBINED_LEN: usize = 1 + AXES * 2;
/// Length, id included, of a three-axis report: 1 + 3 x 2 bytes.
pub const SPLIT_LEN: usize = 1 + 3 * 2;
/// Length, id included, of the shortest button report: the id and one byte of buttons.
pub const MIN_BUTTONS_LEN: usize = 2;
/// Most buttons a report gives: 32, one bit each in a `u32`.
pub const MAX_BUTTONS: usize = 32;

/// One input report, decoded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Report {
    /// All six axes: tx, ty, tz, rx, ry, rz.
    Motion([i16; AXES]),
    /// X, Y, Z alone.
    Translation([i16; 3]),
    /// Rx, Ry, Rz alone.
    Rotation([i16; 3]),
    /// Bit n is button n + 1.
    Buttons(u32),
    /// A report of another id, which this format does not read.
    Ignored(u8),
}

/// Why a report could not be read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParseError {
    /// No bytes at all, not even a report id.
    Empty,
    /// A known report id with fewer bytes than its layout needs.
    TooShort { id: u8, len: usize, needed: usize },
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "empty input report"),
            Self::TooShort { id, len, needed } => {
                write!(f, "input report {id:#04x} is {len} bytes long, its layout needs at least {needed}")
            }
        }
    }
}

impl std::error::Error for ParseError {}

/// The `index`th signed 16-bit little-endian value after the id byte, or 0 when out of range
/// (callers check the length first).
fn axis(bytes: &[u8], index: usize) -> i16 {
    let at = 1 + index * 2;
    match (bytes.get(at), bytes.get(at + 1)) {
        (Some(low), Some(high)) => i16::from_le_bytes([*low, *high]),
        _ => 0,
    }
}

fn three(bytes: &[u8], first: usize) -> [i16; 3] {
    [axis(bytes, first), axis(bytes, first + 1), axis(bytes, first + 2)]
}

fn need(bytes: &[u8], needed: usize) -> Result<(), ParseError> {
    match bytes.first() {
        None => Err(ParseError::Empty),
        Some(id) if bytes.len() < needed => Err(ParseError::TooShort { id: *id, len: bytes.len(), needed }),
        Some(_) => Ok(()),
    }
}

/// Decodes one input report, its id byte first. Total over any input: an unknown id is
/// [`Report::Ignored`], a known one too short for its layout is [`ParseError::TooShort`].
///
/// Report [`ID_MOTION`] of [`COMBINED_LEN`] bytes or more is [`Report::Motion`], of [`SPLIT_LEN`]
/// up to [`COMBINED_LEN`] is [`Report::Translation`]; bytes past the layout are padding.
pub fn parse_report(bytes: &[u8]) -> Result<Report, ParseError> {
    let id = *bytes.first().ok_or(ParseError::Empty)?;
    match id {
        ID_MOTION if bytes.len() >= COMBINED_LEN => {
            let [tx, ty, tz] = three(bytes, 0);
            let [rx, ry, rz] = three(bytes, 3);
            Ok(Report::Motion([tx, ty, tz, rx, ry, rz]))
        }
        ID_MOTION => need(bytes, SPLIT_LEN).map(|()| Report::Translation(three(bytes, 0))),
        ID_ROTATION => need(bytes, SPLIT_LEN).map(|()| Report::Rotation(three(bytes, 0))),
        ID_BUTTONS => {
            need(bytes, MIN_BUTTONS_LEN)?;
            let state = bytes.iter().skip(1).take(MAX_BUTTONS / 8).enumerate().fold(0_u32, |state, (i, byte)| state | (u32::from(*byte) << (8 * i)));
            Ok(Report::Buttons(state))
        }
        other => Ok(Report::Ignored(other)),
    }
}

/// What a report changed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Update {
    /// A sample of all six axes: tx, ty, tz, rx, ry, rz.
    Motion([i16; AXES]),
    /// The buttons that are down (bit n is button n + 1) and those that changed.
    Buttons { state: u32, changed: u32 },
}

/// A half of a split sample waiting for its partner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Half {
    Translation([i16; 3]),
    Rotation([i16; 3]),
}

/// Turns a stream of reports into samples and button edges.
///
/// - A report carrying all six axes gives a sample at once.
/// - Translation and rotation sent in separate reports are merged into one sample when both
///   halves of a pair have arrived, whichever comes first; a half that repeats before its partner
///   arrives is emitted with the other half carried over from the last sample, and still waits
///   for its partner.
/// - Until a rotation report has been seen, a translation gives a sample at once, with the last
///   rotation (zero at first), so a translation-only stream still moves.
/// - Once a rotation report has been seen, report 1 is read as translation only, whatever its
///   length (see the module docs on padding).
/// - Button reports give [`Update::Buttons`] only when the state changes.
#[derive(Debug, Clone, Default)]
pub struct Assembler {
    translation: [i16; 3],
    rotation: [i16; 3],
    pending: Option<Half>,
    split: bool,
    buttons: u32,
}

impl Assembler {
    pub fn new() -> Self {
        Self::default()
    }

    /// Parses `bytes` and applies the report.
    pub fn feed(&mut self, bytes: &[u8]) -> Result<Option<Update>, ParseError> {
        parse_report(bytes).map(|report| self.apply(report))
    }

    /// Applies one decoded report.
    pub fn apply(&mut self, report: Report) -> Option<Update> {
        match report {
            Report::Motion([tx, ty, tz, rx, ry, rz]) if !self.split => {
                self.translation = [tx, ty, tz];
                self.rotation = [rx, ry, rz];
                self.pending = None;
                Some(self.sample())
            }
            // A rotation report was seen: report 1's bytes past the translation are padding.
            Report::Motion([tx, ty, tz, ..]) | Report::Translation([tx, ty, tz]) => self.half(Half::Translation([tx, ty, tz])),
            Report::Rotation(rotation) => {
                self.split = true;
                self.half(Half::Rotation(rotation))
            }
            Report::Buttons(state) => {
                let changed = state ^ self.buttons;
                self.buttons = state;
                (changed != 0).then_some(Update::Buttons { state, changed })
            }
            Report::Ignored(_) => None,
        }
    }

    /// The buttons down after the last button report.
    pub fn buttons(&self) -> u32 {
        self.buttons
    }

    fn sample(&self) -> Update {
        let ([tx, ty, tz], [rx, ry, rz]) = (self.translation, self.rotation);
        Update::Motion([tx, ty, tz, rx, ry, rz])
    }

    fn half(&mut self, half: Half) -> Option<Update> {
        match (half, self.pending) {
            // Translation-only stream: no rotation report ever, so nothing to wait for.
            (Half::Translation(t), _) if !self.split => {
                self.translation = t;
                Some(self.sample())
            }
            // The partner arrived: the pair is complete.
            (Half::Translation(t), Some(Half::Rotation(r))) | (Half::Rotation(r), Some(Half::Translation(t))) => {
                self.translation = t;
                self.rotation = r;
                self.pending = None;
                Some(self.sample())
            }
            // The same half again before its partner: emit it with the other half carried over,
            // and let it wait for its partner in place of the old one.
            (Half::Translation(t), Some(Half::Translation(_))) => {
                self.translation = t;
                self.pending = Some(half);
                Some(self.sample())
            }
            (Half::Rotation(r), Some(Half::Rotation(_))) => {
                self.rotation = r;
                self.pending = Some(half);
                Some(self.sample())
            }
            // The first half of a pair: wait for its partner.
            (_, None) => {
                self.pending = Some(half);
                None
            }
        }
    }
}

/// Counts a firm push reaches on the captured device: ±350 at the cap's stop (the project's own
/// recordings of the SpaceMouse Wireless; `raw-capture.txt` peaks at 314 without reaching the
/// stop). The fallback full scale.
pub const DEFAULT_FULL_SCALE: f64 = 350.0;

/// The largest magnitude [`normalise`] returns.
const NORMALISED_LIMIT: f64 = 1.5;

/// Each axis divided by `full_scale` and clamped to [-1.5, 1.5]; a full_scale that is not a finite
/// positive number falls back to DEFAULT_FULL_SCALE (never divides by zero, never NaN).
pub fn normalise(axes: &[i16; AXES], full_scale: f64) -> [f64; AXES] {
    let scale = if full_scale.is_finite() && full_scale > 0.0 { full_scale } else { DEFAULT_FULL_SCALE };
    axes.map(|value| {
        let ratio = f64::from(value) / scale;
        // A tiny positive scale can overflow to infinity; clamp handles it, and NaN cannot occur
        // because the numerator is finite and the scale positive.
        if ratio.is_nan() { 0.0 } else { ratio.clamp(-NORMALISED_LIMIT, NORMALISED_LIMIT) }
    })
}
