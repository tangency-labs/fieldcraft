//! The 3Dconnexion driver as a second way to read the device (macOS).
//!
//! While the driver's helper runs it holds the device open exclusively, so [`crate::hid`] cannot
//! open it. The driver passes the cap and the buttons on to the programs that registered with it.
//! [`Registration`] lets this one register, through SolidCraft's `solidcraft-3dx-client` (MIT OR Apache-2.0),
//! which loads the driver's own framework at run time; without the driver nothing changes.
//!
//! What the driver sends is handed to the reader thread as reports in 3Dconnexion's fixed format
//! ([`crate::report`]). Calibration, button edges, disconnects and stopping are then the reader's
//! own ([`crate::monitor`]), the same for both ways. While the driver has a device, the reader
//! uses the driver and leaves the HID device alone, so one push never counts twice.

use std::collections::VecDeque;
use std::future::poll_fn;
use std::sync::{Mutex, MutexGuard, OnceLock, PoisonError};
use std::task::{Context, Poll, Waker};

use futures_lite::future::{block_on, or};

use crate::monitor::{Port, Read, Shared};
#[cfg(any(target_os = "macos", test))]
use crate::report::{AXES, COMBINED_LEN, ID_BUTTONS, ID_MOTION};

/// Reports waiting for the reader thread; one more drops the oldest. Consecutive motion reports
/// take one place, so only a storm of button changes reaches it.
#[cfg(any(target_os = "macos", test))]
const MAX_WAITING: usize = 64;

/// What the driver's client thread and the reader thread share.
pub(crate) struct Hub(Mutex<Waiting>);

struct Waiting {
    connected: bool,
    /// Counts the removals: a port opened before one is lost, also when a device is back already.
    removals: u32,
    reports: VecDeque<Vec<u8>>,
    /// The reader thread, waiting for a report or for the driver to take over.
    waker: Option<Waker>,
}

/// The one client the driver knows this program by.
pub(crate) static HUB: Hub = Hub::new();

impl Hub {
    const fn new() -> Hub {
        Hub(Mutex::new(Waiting { connected: false, removals: 0, reports: VecDeque::new(), waker: None }))
    }

    fn lock(&self) -> MutexGuard<'_, Waiting> {
        // A poisoned lock only means a thread panicked while holding it; the data is plain values.
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The driver's device, when it has one. What waited while nobody read is dropped: it is old.
    pub(crate) fn open(&'static self) -> Option<DriverPort> {
        let mut waiting = self.lock();
        waiting.reports.clear();
        waiting.connected.then_some(DriverPort { hub: self, removals: waiting.removals })
    }

    /// Completes when the driver has a device.
    pub(crate) async fn taken_over(&self) {
        poll_fn(|cx| {
            let mut waiting = self.lock();
            if waiting.connected {
                return Poll::Ready(());
            }
            waiting.waker = Some(cx.waker().clone());
            Poll::Pending
        })
        .await;
    }

    /// The next report for a port opened after `removals` removals, or `None` once its device is gone.
    fn poll_next(&self, removals: u32, cx: &Context<'_>) -> Poll<Option<Vec<u8>>> {
        let mut waiting = self.lock();
        if !waiting.connected || waiting.removals != removals {
            return Poll::Ready(None);
        }
        if let Some(report) = waiting.reports.pop_front() {
            return Poll::Ready(Some(report));
        }
        waiting.waker = Some(cx.waker().clone());
        Poll::Pending
    }
}

/// What the driver's client thread tells (macOS, the only system with this driver client).
#[cfg(any(target_os = "macos", test))]
impl Hub {
    fn update(&self, change: impl FnOnce(&mut Waiting)) {
        let waker = {
            let mut waiting = self.lock();
            change(&mut waiting);
            waiting.waker.take()
        };
        if let Some(waker) = waker {
            waker.wake();
        }
    }

    fn added(&self) {
        self.update(|w| w.connected = true);
    }

    fn removed(&self) {
        self.update(|w| {
            w.connected = false;
            w.removals = w.removals.wrapping_add(1);
            w.reports.clear();
        });
    }

    /// A cap that moves or a button that is down says that there is a device, also after another
    /// one was removed. A report at rest does not: it can be the last of a device that is gone.
    fn report(&self, report: Vec<u8>) {
        self.update(|w| {
            if !w.connected && report.iter().skip(1).all(|byte| *byte == 0) {
                return;
            }
            w.connected = true;
            let motion = |r: &[u8]| r.first() == Some(&ID_MOTION);
            if motion(&report) && w.reports.back().is_some_and(|last| motion(last)) {
                w.reports.pop_back();
            } else if w.reports.len() >= MAX_WAITING {
                w.reports.pop_front();
            }
            w.reports.push_back(report);
        });
    }

    fn axes(&self, translation: [i16; 3], rotation: [i16; 3]) {
        let mut report = Vec::with_capacity(1 + AXES * 2);
        report.push(ID_MOTION);
        report.extend(translation.into_iter().chain(rotation).flat_map(i16::to_le_bytes));
        debug_assert_eq!(report.len(), COMBINED_LEN);
        self.report(report);
    }

    fn buttons(&self, down: u32) {
        let mut report = vec![ID_BUTTONS];
        report.extend(down.to_le_bytes());
        self.report(report);
    }
}

/// The driver's device, read as any other.
pub(crate) struct DriverPort {
    hub: &'static Hub,
    removals: u32,
}

impl Port for DriverPort {
    fn read(&mut self, buf: &mut [u8], shared: &Shared) -> Read {
        block_on(or(
            async {
                shared.stop_signal().await;
                Read::Stopped
            },
            async {
                let Some(report) = poll_fn(|cx| self.hub.poll_next(self.removals, cx)).await else { return Read::Lost };
                let n = report.len().min(buf.len());
                if let (Some(to), Some(from)) = (buf.get_mut(..n), report.get(..n)) {
                    to.copy_from_slice(from);
                }
                Read::Report(n)
            },
        ))
    }
}

/// How the driver lists this program, once it may register ([`Registration::allow`]).
static NAME: OnceLock<String> = OnceLock::new();

/// Lets this program register with the 3Dconnexion driver; dropping it leaves the driver. The
/// driver keeps a program that has gone registered, and the next one to register then gets nothing
/// until the device is plugged in again: hold this in `main`, so that every end of it leaves.
#[must_use = "dropping it leaves the driver"]
pub struct Registration(());

impl Registration {
    /// From here on the first reader that starts ([`crate::SpaceMouse::start`]) registers this
    /// program, which the driver lists as `name`. Without this (tests, other programs) nothing
    /// registers, and while the 3D mouse is off in the settings no reader starts.
    pub fn allow(name: &str) -> Registration {
        let _ = NAME.set(name.to_owned());
        Registration(())
    }
}

impl Drop for Registration {
    fn drop(&mut self) {
        stop();
    }
}

/// Registers once per process, when allowed, without waiting for the driver. Does nothing when the
/// driver is not installed, and on other platforms than macOS.
pub(crate) fn register() {
    #[cfg(target_os = "macos")]
    {
        use solidcraft_3dx_client::{Error, Event};
        let Some(name) = NAME.get() else { return };
        let started = solidcraft_3dx_client::start(
            name,
            |event| match event {
                Event::DeviceAdded => HUB.added(),
                Event::DeviceRemoved => HUB.removed(),
                Event::Axes { translation, rotation } => HUB.axes(translation, rotation),
                Event::Buttons(down) => HUB.buttons(down),
            },
            |outcome| match outcome {
                Ok(()) => log::info!("3D mouse: registered with the 3Dconnexion driver"),
                Err(e) => log::info!("3D mouse: reading the device directly: {e}"),
            },
        );
        match started {
            // The reader was switched off and on again: the client is still there.
            Ok(()) | Err(Error::AlreadyStarted) => {}
            Err(e) => log::info!("3D mouse: reading the device directly: {e}"),
        }
    }
}

/// Leaves the driver; harmless when nothing registered, and a second time.
pub fn stop() {
    #[cfg(target_os = "macos")]
    solidcraft_3dx_client::stop();
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hub() -> &'static Hub {
        Box::leak(Box::new(Hub::new()))
    }

    fn read(port: &mut DriverPort, shared: &Shared) -> Option<Vec<u8>> {
        let mut buf = [0; 32];
        match port.read(&mut buf, shared) {
            Read::Report(n) => Some(buf[..n].to_vec()),
            Read::Stopped | Read::Lost => None,
        }
    }

    #[test]
    fn what_the_driver_sends_reads_as_the_fixed_format() {
        let (hub, shared) = (hub(), Shared::default());
        assert!(hub.open().is_none(), "no device yet");
        hub.added();
        let mut port = hub.open().expect("the driver has a device");
        hub.axes([1, -2, 350], [-350, 5, -6]);
        hub.buttons(1 << 31 | 1);
        let mut decoder = crate::Decoder::fixed();
        let motion = decoder.feed(&read(&mut port, &shared).unwrap()).unwrap();
        assert_eq!(motion.motion, Some([1, -2, 350, -350, 5, -6]));
        let buttons = decoder.feed(&read(&mut port, &shared).unwrap()).unwrap();
        assert_eq!(buttons.buttons.map(|b| b.state), Some(1 << 31 | 1));
        hub.removed();
        assert!(matches!(port.read(&mut [0; 32], &shared), Read::Lost));
        assert!(hub.open().is_none());
        hub.axes([0; 3], [0; 3]);
        assert!(hub.open().is_none(), "a last message does not bring a removed device back");
        hub.added();
        assert!(hub.open().is_some(), "plugged in again");
    }

    #[test]
    fn a_second_device_goes_on_after_the_first_is_removed() {
        let (hub, shared) = (hub(), Shared::default());
        hub.added();
        hub.added();
        hub.removed();
        hub.axes([0, 7, 0], [0; 3]);
        let mut port = hub.open().expect("the other device moves");
        hub.axes([0, 8, 0], [0; 3]);
        assert_eq!(crate::parse_report(&read(&mut port, &shared).unwrap()), Ok(crate::Report::Motion([0, 8, 0, 0, 0, 0])));
    }

    #[test]
    fn a_removal_the_reader_missed_still_ends_its_session() {
        let (hub, shared) = (hub(), Shared::default());
        hub.added();
        let mut port = hub.open().unwrap();
        hub.removed();
        hub.added();
        hub.buttons(1);
        assert!(matches!(port.read(&mut [0; 32], &shared), Read::Lost), "so a held button is released");
        assert!(hub.open().is_some());
    }

    #[test]
    fn a_slow_reader_gets_the_newest_motion_and_the_queue_stays_short() {
        let (hub, shared) = (hub(), Shared::default());
        hub.added();
        let mut port = hub.open().unwrap();
        for x in 0..1000 {
            hub.axes([x, 0, 0], [0; 3]);
        }
        assert_eq!(hub.lock().reports.len(), 1);
        let newest = read(&mut port, &shared).unwrap();
        assert_eq!(crate::parse_report(&newest), Ok(crate::Report::Motion([999, 0, 0, 0, 0, 0])));
        for n in 0..1000 {
            hub.buttons(n);
        }
        assert_eq!(hub.lock().reports.len(), MAX_WAITING);
    }

    #[test]
    fn a_waiting_reader_wakes_for_the_driver() {
        let hub = hub();
        let reader = std::thread::spawn(move || {
            block_on(hub.taken_over());
            let mut port = hub.open().unwrap();
            read(&mut port, &Shared::default())
        });
        std::thread::sleep(std::time::Duration::from_millis(20));
        hub.added();
        // Until the reader has opened the device, what is sent is dropped as old: send until it ends.
        while !reader.is_finished() {
            hub.buttons(2);
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
        assert_eq!(reader.join().unwrap(), Some(vec![ID_BUTTONS, 2, 0, 0, 0]));
    }
}
