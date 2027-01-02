//! The operating system's HID devices through `async-hid` (MIT; pure Rust, no C library: Win32,
//! hidraw and IOHIDManager backends).
//!
//! `async-hid` is async; this layer drives it from its own thread with `futures_lite::block_on`,
//! so no async runtime is added to the application.
//!
//! Devices are opened with [`Device::open_readable`] only: read access, shared with other
//! readers (on Windows `CreateFileW` with read access and `FILE_SHARE_READ | FILE_SHARE_WRITE`),
//! which is what lets the vendor driver keep its own handle. Nothing here writes a report.
//!
//! Every HID Multi-axis Controller is a candidate, whoever made it ([`is_multi_axis_controller`]),
//! and so is a listed 3D mouse whose usage the backend could not read
//! ([`is_known_3d_mouse_of_unknown_usage`]).
//! Its report descriptor, where the platform hands it over, picks the layout
//! ([`crate::layout`]): on Linux it is the read-only sysfs file `device/report_descriptor` beside
//! the hidraw node `async-hid` names. Windows has no user-mode API for the raw descriptor (only the
//! HID class driver's preparsed data) and `async-hid` 0.5.3 exposes none on any platform, so there
//! and on macOS a device is read through 3Dconnexion's fixed format.
//!
//! With several candidates connected they are tried in the order of `rank_candidates`: a
//! 3Dconnexion/Logitech device before a device with a descriptor before the rest, so an unrelated
//! multi-axis controller never hides a real 3D mouse.
//!
//! Calibrations ([`crate::SpaceMouse::set_calibration`]) are keyed per `(vendor id, product id)`,
//! not per physical device: two caps on the same receiver product share one calibration.

use async_hid::{AsyncHidRead, Device, DeviceReader, HidBackend};
use futures_lite::StreamExt;
use futures_lite::future::{block_on, or};

use crate::driver::{DriverPort, HUB};
use crate::ids::{VENDOR_3DCONNEXION, display_name, is_known_3d_mouse_of_unknown_usage, is_motion_controller, is_multi_axis_controller};
use crate::layout::{Decoder, LayoutSource};
use crate::monitor::{DeviceSummary, Port, Read, Shared, Source};

pub(crate) struct HidSource {
    backend: HidBackend,
}

impl HidSource {
    pub(crate) fn new() -> Self {
        Self { backend: HidBackend::default() }
    }

    /// Which 3D mouse the driver reads. The driver does not say, but a device it holds is still
    /// listed: the one 3D mouse there is, or 3Dconnexion's vendor id with no product when several
    /// are attached, as their buttons differ.
    async fn attached(&self) -> DeviceSummary {
        let mut found: Option<(u16, u16, String)> = None;
        let mut several = false;
        if let Ok(devices) = self.backend.enumerate().await {
            let mut devices = devices.take(MAX_SCANNED);
            while let Some(d) = devices.next().await {
                let listed = is_motion_controller(d.vendor_id, d.usage_page, d.usage_id)
                    || is_known_3d_mouse_of_unknown_usage(d.vendor_id, d.product_id, d.usage_page, d.usage_id);
                if listed {
                    several |= found.as_ref().is_some_and(|(vendor, product, _)| (*vendor, *product) != (d.vendor_id, d.product_id));
                    found.get_or_insert((d.vendor_id, d.product_id, d.name.clone()));
                }
            }
        }
        let (vendor_id, product_id, name) = found.filter(|_| !several).unwrap_or((VENDOR_3DCONNEXION, 0, String::new()));
        DeviceSummary { name: display_name(vendor_id, product_id, &name), vendor_id, product_id, layout: LayoutSource::Fixed }
    }
}

impl Source for HidSource {
    type Port = AnyPort;

    fn find(&mut self) -> Option<(DeviceSummary, AnyPort, Decoder)> {
        if let Some(port) = HUB.open() {
            return Some((block_on(self.attached()), AnyPort::Driver(port), Decoder::fixed()));
        }
        block_on(async {
            let mut devices = match self.backend.enumerate().await {
                Ok(d) => d,
                Err(e) => {
                    log::debug!("3D mouse: HID enumeration failed: {e}");
                    return None;
                }
            };
            // Every multi-axis controller interface, any vendor, ranked by `rank_candidates`
            // (a real 3D mouse before an unrelated device); the first one that opens wins.
            // The candidate cap is applied with priority in mind: once it is reached, a
            // 3Dconnexion-class device still replaces an unrelated one, so many generic
            // controllers enumerated first cannot hide a SpaceMouse. The scan itself is bounded too.
            let mut found: Vec<(Candidate, Device, Option<Vec<u8>>)> = Vec::new();
            let mut scanned = 0_usize;
            while let Some(device) = devices.next().await {
                scanned += 1;
                if scanned > MAX_SCANNED {
                    break;
                }
                // A listed 3D mouse whose usage the backend could not read (usage 0/0) is opened
                // too, and read through the fixed format; nothing else of unknown usage is.
                let unknown_usage = is_known_3d_mouse_of_unknown_usage(device.vendor_id, device.product_id, device.usage_page, device.usage_id);
                if !is_multi_axis_controller(device.usage_page, device.usage_id) && !unknown_usage {
                    continue;
                }
                let motion_controller = unknown_usage || is_motion_controller(device.vendor_id, device.usage_page, device.usage_id);
                if found.len() >= MAX_CANDIDATES {
                    let Some(unrelated) = found.iter().rposition(|(c, _, _)| !c.motion_controller).filter(|_| motion_controller) else {
                        continue;
                    };
                    found.remove(unrelated);
                }
                let descriptor = report_descriptor(&device);
                let candidate = Candidate {
                    vendor_id: device.vendor_id,
                    product_id: device.product_id,
                    path: format!("{:?}", device.id),
                    motion_controller,
                    // A descriptor counts only when it describes a usable layout: one that names
                    // no motion axes is read through the fixed format like no descriptor at all.
                    has_descriptor: descriptor.as_deref().and_then(Decoder::from_descriptor).is_some(),
                };
                found.push((candidate, device, descriptor));
            }
            let candidates: Vec<Candidate> = found.iter().map(|(c, _, _)| c.clone()).collect();
            let mut slots: Vec<Option<(Device, Option<Vec<u8>>)>> = found.into_iter().map(|(_, d, desc)| Some((d, desc))).collect();
            for index in rank_candidates(&candidates) {
                let Some((device, descriptor)) = slots.get_mut(index).and_then(Option::take) else { continue };
                match device.open_readable().await {
                    Ok(reader) => {
                        let decoder = Decoder::new(descriptor.as_deref());
                        if descriptor.is_none() && !is_motion_controller(device.vendor_id, device.usage_page, device.usage_id) {
                            log::info!(
                                "3D mouse {:04x}:{:04x}: no report descriptor on this platform; reading it as 3Dconnexion's report format",
                                device.vendor_id,
                                device.product_id
                            );
                        }
                        let summary = DeviceSummary {
                            name: display_name(device.vendor_id, device.product_id, &device.name),
                            vendor_id: device.vendor_id,
                            product_id: device.product_id,
                            layout: decoder.source(),
                        };
                        return Some((summary, AnyPort::Hid(HidPort { reader }), decoder));
                    }
                    Err(e) => log::debug!("3D mouse: could not open {:04x}:{:04x}: {e}", device.vendor_id, device.product_id),
                }
            }
            None
        })
    }
}

/// More candidates than this are not kept (a hostile enumeration cannot grow memory).
const MAX_CANDIDATES: usize = 64;
/// More enumerated HID interfaces than this are not looked at (a bound on the scan's time).
const MAX_SCANNED: usize = 4096;

/// What ranking needs to know about one multi-axis controller interface.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Candidate {
    vendor_id: u16,
    product_id: u16,
    /// The platform's device id, as text: a stable tie-break.
    path: String,
    /// 3Dconnexion or Logitech ([`is_motion_controller`]).
    motion_controller: bool,
    /// The platform handed over a report descriptor that describes a usable layout.
    has_descriptor: bool,
}

/// The order in which to try the candidates (indices into `candidates`), deterministic whatever
/// order the OS enumerated them in: a 3Dconnexion/Logitech device first, then devices with a
/// descriptor that describes a usable layout (so their layout is known, not assumed), then the rest; ties by vendor id,
/// product id and path. Without a descriptor (Windows, macOS) an unrelated multi-axis device
/// would be read with 3Dconnexion's fixed format, so it must never hide a real 3D mouse.
fn rank_candidates(candidates: &[Candidate]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..candidates.len()).collect();
    order.sort_by_cached_key(|&i| {
        candidates.get(i).map(|c| (!c.motion_controller, !c.has_descriptor, c.vendor_id, c.product_id, c.path.clone(), i)).unwrap_or((
            true,
            true,
            u16::MAX,
            u16::MAX,
            String::new(),
            i,
        ))
    });
    order
}

/// Linux caps report descriptors at 4096 bytes (`HID_MAX_DESCRIPTOR_SIZE`); a longer file is not
/// a descriptor, and the parser would ignore the rest anyway.
#[cfg(target_os = "linux")]
const MAX_DESCRIPTOR_BYTES: u64 = 4096;

/// The device's report descriptor: on Linux the sysfs file beside its hidraw node, read only.
#[cfg(target_os = "linux")]
fn report_descriptor(device: &Device) -> Option<Vec<u8>> {
    use std::io::Read as _;
    let async_hid::DeviceId::DevPath(path) = &device.id else { return None };
    let file = std::fs::File::open(path.join("device/report_descriptor")).ok()?;
    let mut bytes = Vec::new();
    file.take(MAX_DESCRIPTOR_BYTES).read_to_end(&mut bytes).ok()?;
    (!bytes.is_empty()).then_some(bytes)
}

/// Windows and macOS: `async-hid` 0.5.3 does not hand the descriptor over (and Windows has no
/// user-mode API for the raw one), so the fixed format applies.
#[cfg(not(target_os = "linux"))]
fn report_descriptor(_device: &Device) -> Option<Vec<u8>> {
    None
}

/// A device read directly, or through the 3Dconnexion driver.
pub(crate) enum AnyPort {
    Hid(HidPort),
    Driver(DriverPort),
}

impl Port for AnyPort {
    fn read(&mut self, buf: &mut [u8], shared: &Shared) -> Read {
        match self {
            AnyPort::Hid(port) => port.read(buf, shared),
            AnyPort::Driver(port) => port.read(buf, shared),
        }
    }
}

pub(crate) struct HidPort {
    reader: DeviceReader,
}

impl Port for HidPort {
    fn read(&mut self, buf: &mut [u8], shared: &Shared) -> Read {
        // The device sends nothing at rest, so the read may wait for ever: race it with the
        // stop signal so dropping the handle ends the thread.
        // The stop signal is polled first (`or` polls its first future first), so a stop wins
        // over a report that is ready at the same moment and a device streaming reports cannot
        // keep the thread alive after its handle was dropped.
        block_on(or(
            async {
                shared.stop_signal().await;
                Read::Stopped
            },
            // The driver has a device: the next search reads it through the driver.
            or(
                async {
                    HUB.taken_over().await;
                    Read::Lost
                },
                async {
                    match self.reader.read_input_report(buf).await {
                        Ok(n) => Read::Report(n),
                        Err(e) => {
                            log::debug!("3D mouse: read failed: {e}");
                            Read::Lost
                        }
                    }
                },
            ),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(vendor_id: u16, product_id: u16, path: &str, motion_controller: bool, has_descriptor: bool) -> Candidate {
        Candidate { vendor_id, product_id, path: path.into(), motion_controller, has_descriptor }
    }

    #[test]
    fn real_3d_mouse_beats_other_vendors() {
        let list = [c(0x1234, 1, "a", false, false), c(0x256F, 0xC635, "b", true, false)];
        assert_eq!(rank_candidates(&list), vec![1, 0]);
    }

    #[test]
    fn descriptor_beats_none_among_non_motion_devices() {
        let list = [c(0x1000, 1, "a", false, false), c(0x2000, 1, "b", false, true)];
        assert_eq!(rank_candidates(&list), vec![1, 0]);
    }

    #[test]
    fn motion_controller_without_descriptor_beats_foreign_with_descriptor() {
        let list = [c(0x1000, 1, "a", false, true), c(0x046D, 0xC626, "b", true, false)];
        assert_eq!(rank_candidates(&list), vec![1, 0]);
    }

    #[test]
    fn ties_are_stable_whatever_the_enumeration_order() {
        let a = c(0x256F, 1, "p1", true, false);
        let b = c(0x256F, 1, "p2", true, false);
        let d = c(0x256F, 2, "p0", true, false);
        let one = [a.clone(), b.clone(), d.clone()];
        let two = [d.clone(), b.clone(), a.clone()];
        let names = |l: &[Candidate]| rank_candidates(l).into_iter().map(|i| l[i].path.clone()).collect::<Vec<_>>();
        assert_eq!(names(&one), names(&two));
        assert_eq!(names(&one), vec!["p1", "p2", "p0"]);
    }

    #[test]
    fn empty_and_single() {
        assert!(rank_candidates(&[]).is_empty());
        assert_eq!(rank_candidates(&[c(1, 1, "x", false, false)]), vec![0]);
    }
}
