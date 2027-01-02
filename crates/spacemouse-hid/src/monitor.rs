//! The background reader: finds a device, reads it, hands the newest sample to the UI thread and
//! starts over when the device goes away.
//!
//! The thread never touches UI state. The consumer calls [`SpaceMouse::poll`] once per frame; it
//! takes a short lock, copies out the newest motion sample and drains the queued events, and
//! never waits for the device. Motion is a single slot that each new report overwrites
//! ("drain and keep the latest"), so a slow frame can never build a backlog; button edges and
//! connection changes are queued (bounded) because losing one would matter.
//!
//! The device is only ever read: [`Port`] has no write method, so no code path of this layer can
//! send an output or feature report (the test double in the tests has the same shape).

use std::collections::VecDeque;
use std::future::Future;
use std::pin::Pin;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::task::{Context, Poll as TaskPoll, Waker};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use solidcraft_ui_kit::space_mouse::Calibration;

use crate::layout::{Decoded, Decoder, LayoutSource};
use crate::report::AXES;

/// The device sends nothing while the cap rests, so a sample older than this is a cap at rest.
/// 120 ms is several report periods (the receiver reports at roughly 60 to 250 Hz) and short
/// enough that a released cap stops the view at once.
pub const REST_TIMEOUT: Duration = Duration::from_millis(120);
/// How long to wait between searches while no device is found. This bounds the hot-plug delay.
const RESCAN: Duration = Duration::from_millis(1500);
/// Pause after a device is lost before searching again.
const AFTER_LOSS: Duration = Duration::from_millis(250);
/// Queued events beyond this are dropped (the oldest first). A hostile device cannot grow memory.
const MAX_EVENTS: usize = 256;
/// Read buffer: 4096 bytes plus the report id, the largest report Linux hidraw delivers
/// (`HID_MAX_BUFFER_SIZE`). That is an assumption about the backends, not checked against the
/// descriptor: a longer report would arrive cut short and the decoder drops it, never misreads it.
/// 3D mice send reports of 7 to 13 bytes. Allocated once per device session.
const READ_BUF: usize = 4096 + 1;
/// Calibrations kept per device ([`SpaceMouse::set_calibration`]); setting one more drops the
/// oldest, so a caller in a loop cannot grow memory.
pub const MAX_CALIBRATIONS: usize = 16;

/// Which device was found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeviceSummary {
    /// Product name from the id table ("3Dconnexion device" for an id not in it), or another
    /// vendor's own product string ([`crate::ids::display_name`]).
    pub name: String,
    pub vendor_id: u16,
    pub product_id: u16,
    /// Whether its reports are read through its report descriptor or 3Dconnexion's fixed format.
    pub layout: LayoutSource,
}

/// The newest complete motion sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MotionSample {
    /// Counts on 3Dconnexion's scale (about ±350 at full deflection; a descriptor-read device is
    /// scaled to exactly that): translation x, y, z then rotation x, y, z, in the device
    /// frame, or on 3Dconnexion's canonical axes when the device has a calibration
    /// ([`SpaceMouse::set_calibration`]).
    pub axes: [i16; AXES],
    /// Pressed buttons when the sample was taken, bit n = button n.
    pub buttons: u32,
    /// When the report arrived.
    pub at: Instant,
    /// Counts samples since the device connected, so a consumer can tell a new one from a re-read.
    pub sequence: u64,
}

impl MotionSample {
    /// The axes as they should be applied at `now`: the sample itself while it is fresh (younger
    /// than [`REST_TIMEOUT`]), all zeros once it is [`REST_TIMEOUT`] old or older (the cap is at
    /// rest; never act on a stale value).
    pub fn axes_at(&self, now: Instant) -> [i16; AXES] {
        if now.saturating_duration_since(self.at) >= REST_TIMEOUT { [0; AXES] } else { self.axes }
    }

    /// [`Self::axes_at`] scaled by [`crate::normalise`].
    pub fn normalised_at(&self, now: Instant, full_scale: f64) -> [f64; AXES] {
        crate::report::normalise(&self.axes_at(now), full_scale)
    }
}

/// Something that happened to the device, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DeviceEvent {
    /// A device was found and opened.
    Connected(DeviceSummary),
    /// The device went away (unplugged, receiver removed, read failed). The search resumes. If
    /// any button was held, a [`DeviceEvent::Buttons`] releasing all of them (`state` 0) comes
    /// just before this event, so no button can stay stuck down.
    Disconnected,
    /// The button state changed.
    Buttons { state: u32, changed: u32, at: Instant },
}

/// What [`SpaceMouse::poll`] returns.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Polled {
    /// The newest motion sample, if the device has sent any since it connected. It stays the same
    /// value across polls until a newer report arrives; use [`MotionSample::axes_at`] to see
    /// rest. `None` after a disconnect.
    pub motion: Option<MotionSample>,
    /// Events since the previous poll, oldest first.
    pub events: Vec<DeviceEvent>,
}

#[derive(Default)]
struct State {
    motion: Option<MotionSample>,
    events: VecDeque<DeviceEvent>,
}

/// State shared between the reader thread and the handle.
#[derive(Default)]
pub(crate) struct Shared {
    state: Mutex<State>,
    stop: AtomicBool,
    waker: Mutex<Option<Waker>>,
    sleeper: Mutex<()>,
    wake_sleeper: Condvar,
    /// Called on the reader thread after each new motion sample or event (see
    /// [`SpaceMouse::start_with_notify`]).
    notify: Option<Notify>,
    /// Per-device calibrations by (vendor id, product id), oldest first, at most
    /// [`MAX_CALIBRATIONS`].
    calibrations: Mutex<Vec<((u16, u16), Calibration)>>,
}

/// What the reader thread calls when something new is ready to poll.
type Notify = Box<dyn Fn() + Send + Sync>;

fn locked<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    // A poisoned lock only means a thread panicked while holding it; the data is plain values.
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

impl Shared {
    pub(crate) fn stopped(&self) -> bool {
        self.stop.load(Ordering::Acquire)
    }

    fn request_stop(&self) {
        self.stop.store(true, Ordering::Release);
        if let Some(w) = locked(&self.waker).take() {
            w.wake();
        }
        let _guard = locked(&self.sleeper);
        self.wake_sleeper.notify_all();
    }

    /// Sleeps for `dur`, or less when a stop is requested.
    fn sleep(&self, dur: Duration) {
        let guard = locked(&self.sleeper);
        let _ = self.wake_sleeper.wait_timeout_while(guard, dur, |_| !self.stopped());
    }

    /// A future that completes when a stop is requested.
    pub(crate) fn stop_signal(&self) -> StopSignal<'_> {
        StopSignal(self)
    }

    fn push_event(&self, event: DeviceEvent) {
        let mut st = locked(&self.state);
        if st.events.len() >= MAX_EVENTS {
            st.events.pop_front();
        }
        st.events.push_back(event);
        drop(st);
        self.notify();
    }

    fn notify(&self) {
        if let Some(n) = &self.notify {
            n();
        }
    }

    fn set_motion(&self, axes: [i16; AXES], buttons: u32, sequence: u64) {
        locked(&self.state).motion = Some(MotionSample { axes, buttons, at: Instant::now(), sequence });
        self.notify();
    }

    fn clear_motion(&self) {
        locked(&self.state).motion = None;
    }

    /// `raw` through the device's calibration, or unchanged when it has none.
    fn calibrated(&self, device: (u16, u16), raw: [i16; AXES]) -> [i16; AXES] {
        match locked(&self.calibrations).iter().find(|(key, _)| *key == device) {
            Some((_, calibration)) => calibration.apply(raw),
            None => raw,
        }
    }

    /// Stores (Some) or removes (None) a device's calibration; false, and nothing changes, for
    /// a calibration that isn't usable.
    fn set_calibration(&self, device: (u16, u16), calibration: Option<Calibration>) -> bool {
        if calibration.is_some_and(|c| !c.is_usable()) {
            return false;
        }
        let mut table = locked(&self.calibrations);
        table.retain(|(key, _)| *key != device);
        if let Some(calibration) = calibration {
            if table.len() >= MAX_CALIBRATIONS {
                table.remove(0);
            }
            table.push((device, calibration));
        }
        true
    }

    fn take(&self) -> Polled {
        let mut st = locked(&self.state);
        Polled { motion: st.motion, events: st.events.drain(..).collect() }
    }
}

/// Completes when [`Shared::request_stop`] has been called.
pub(crate) struct StopSignal<'a>(&'a Shared);

impl Future for StopSignal<'_> {
    type Output = ();

    fn poll(self: Pin<&mut Self>, cx: &mut Context<'_>) -> TaskPoll<()> {
        if self.0.stopped() {
            return TaskPoll::Ready(());
        }
        *locked(&self.0.waker) = Some(cx.waker().clone());
        // A stop requested between the check and the registration would otherwise be missed.
        if self.0.stopped() { TaskPoll::Ready(()) } else { TaskPoll::Pending }
    }
}

/// How a read ended.
pub(crate) enum Read {
    /// This many bytes of a report are in the buffer.
    Report(usize),
    /// A stop was requested.
    Stopped,
    /// The device is gone or the read failed.
    Lost,
}

/// An open device, read only: there is deliberately no way to write to it.
pub(crate) trait Port {
    /// Waits for the next input report (report id first) or a stop.
    fn read(&mut self, buf: &mut [u8], shared: &Shared) -> Read;
}

/// Finds and opens a motion controller.
pub(crate) trait Source {
    type Port: Port;
    /// One blocking search: the device, its open port and the decoder for its reports (from its
    /// report descriptor when one could be read). `None` when no device could be found and opened.
    fn find(&mut self) -> Option<(DeviceSummary, Self::Port, Decoder)>;
}

/// The reader thread's body: find, read until lost, repeat, until stopped.
pub(crate) fn run<S: Source>(mut source: S, shared: &Shared, rescan: Duration, after_loss: Duration) {
    while !shared.stopped() {
        let Some((summary, port, decoder)) = source.find() else {
            shared.sleep(rescan);
            continue;
        };
        log::info!(
            "3D mouse connected: {} ({:04x}:{:04x}, {} layout)",
            summary.name,
            summary.vendor_id,
            summary.product_id,
            decoder.source().label()
        );
        let device = (summary.vendor_id, summary.product_id);
        shared.push_event(DeviceEvent::Connected(summary));
        let (ended_by_stop, held) = read_session(port, decoder, device, shared);
        shared.clear_motion();
        if ended_by_stop {
            return;
        }
        log::info!("3Dconnexion device disconnected");
        if held != 0 {
            shared.push_event(DeviceEvent::Buttons { state: 0, changed: held, at: Instant::now() });
        }
        shared.push_event(DeviceEvent::Disconnected);
        shared.sleep(after_loss);
    }
}

/// Reads one device until it is lost (`false`) or a stop is requested (`true`), and returns that
/// with the buttons still held when it ended.
fn read_session<P: Port>(mut port: P, mut decoder: Decoder, device: (u16, u16), shared: &Shared) -> (bool, u32) {
    let mut buf = vec![0u8; READ_BUF];
    let mut sequence = 0u64;
    loop {
        // A stop requested between reports ends the session at once.
        if shared.stopped() {
            return (true, decoder.buttons());
        }
        match port.read(&mut buf, shared) {
            Read::Stopped => return (true, decoder.buttons()),
            Read::Lost => return (false, decoder.buttons()),
            Read::Report(n) => {
                let Some(bytes) = buf.get(..n) else { continue };
                match decoder.feed(bytes) {
                    Ok(Decoded { motion, buttons }) => {
                        // Buttons first: a report carrying both is a press with the cap moving,
                        // and the sample then carries the new button state.
                        if let Some(b) = buttons {
                            shared.push_event(DeviceEvent::Buttons { state: b.state, changed: b.changed, at: Instant::now() });
                        }
                        if let Some(axes) = motion {
                            sequence = sequence.wrapping_add(1);
                            shared.set_motion(shared.calibrated(device, axes), decoder.buttons(), sequence);
                        }
                    }
                    Err(e) => log::trace!("3D mouse: dropped a malformed report: {e}"),
                }
            }
        }
    }
}

/// Handle to the background reader. Dropping it stops the thread and waits for it to end.
///
/// With no device present this does nothing visible: no error, no event, a cheap re-search every
/// 1.5 s so a device plugged in later is picked up.
pub struct SpaceMouse {
    shared: Arc<Shared>,
    thread: Option<JoinHandle<()>>,
}

impl SpaceMouse {
    /// Starts the reader thread on the system's HID devices. Fails only when the operating
    /// system refuses to create a thread.
    pub fn start() -> std::io::Result<Self> {
        crate::driver::register();
        Self::spawn(crate::hid::HidSource::new(), RESCAN, AFTER_LOSS, None)
    }

    /// [`Self::start`], and `notify` is called on the reader thread after every new motion
    /// sample and every queued event, so an event-driven UI can wake up to poll (egui:
    /// `move || ctx.request_repaint()`) instead of polling on a timer while the cap rests. It
    /// must be cheap and must not call back into this handle.
    pub fn start_with_notify(notify: impl Fn() + Send + Sync + 'static) -> std::io::Result<Self> {
        crate::driver::register();
        Self::spawn(crate::hid::HidSource::new(), RESCAN, AFTER_LOSS, Some(Box::new(notify)))
    }

    pub(crate) fn spawn<S: Source + Send + 'static>(
        source: S,
        rescan: Duration,
        after_loss: Duration,
        notify: Option<Notify>,
    ) -> std::io::Result<Self> {
        let shared = Arc::new(Shared { notify, ..Shared::default() });
        let for_thread = Arc::clone(&shared);
        let thread = std::thread::Builder::new().name("spacemouse-hid".into()).spawn(move || run(source, &for_thread, rescan, after_loss))?;
        Ok(Self { shared, thread: Some(thread) })
    }

    /// The newest motion sample and the events since the last call. Never blocks on the device.
    pub fn poll(&self) -> Polled {
        self.shared.take()
    }

    /// Sets (Some) or clears (None) the calibration of the device with this vendor and product
    /// id: from the next report on, its samples are [`Calibration::apply`]'d onto 3Dconnexion's
    /// canonical axes, its own rest and dead zone at 0 and full deflection at ±350, before
    /// anything else sees them. Keyed per `(vendor_id, product_id)`, not per physical device: two
    /// caps on the same receiver product share one calibration. Kept for the life of the handle, across unplugging, for up to
    /// [`MAX_CALIBRATIONS`] devices. Returns false, and changes nothing, when the calibration
    /// isn't usable ([`Calibration::is_usable`]: one from a hand-edited settings file could turn
    /// any touch of the cap into full speed). The hook a calibration wizard and saved settings
    /// use; the device layer itself never calibrates.
    pub fn set_calibration(&self, vendor_id: u16, product_id: u16, calibration: Option<Calibration>) -> bool {
        self.shared.set_calibration((vendor_id, product_id), calibration)
    }
}

impl Drop for SpaceMouse {
    fn drop(&mut self) {
        self.shared.request_stop();
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc::{Receiver, Sender, channel};

    /// What a scripted port does next.
    enum Step {
        Report(Vec<u8>),
        Lose,
    }

    /// A port fed from a channel; it can only read (the trait has no write).
    struct ScriptPort {
        rx: Receiver<Step>,
    }

    impl Port for ScriptPort {
        fn read(&mut self, buf: &mut [u8], shared: &Shared) -> Read {
            loop {
                if shared.stopped() {
                    return Read::Stopped;
                }
                match self.rx.recv_timeout(Duration::from_millis(5)) {
                    Ok(Step::Report(bytes)) => {
                        let n = bytes.len().min(buf.len());
                        buf[..n].copy_from_slice(&bytes[..n]);
                        return Read::Report(n);
                    }
                    Ok(Step::Lose) | Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => return Read::Lost,
                    Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {}
                }
            }
        }
    }

    /// Hands out ports as the test "plugs" them in. Its devices have `descriptor` (None: one that
    /// can't be read, so the fixed format, as every device on Windows).
    struct ScriptSource {
        plugged: Receiver<Receiver<Step>>,
        descriptor: Option<Vec<u8>>,
    }

    impl Source for ScriptSource {
        type Port = ScriptPort;
        fn find(&mut self) -> Option<(DeviceSummary, ScriptPort, Decoder)> {
            let rx = self.plugged.recv_timeout(Duration::from_millis(5)).ok()?;
            let decoder = Decoder::new(self.descriptor.as_deref());
            let summary = DeviceSummary { name: "Test device".into(), vendor_id: 0x256F, product_id: 0xC652, layout: decoder.source() };
            Some((summary, ScriptPort { rx }, decoder))
        }
    }

    fn start() -> (SpaceMouse, Sender<Receiver<Step>>) {
        start_with(None)
    }

    fn start_with(descriptor: Option<Vec<u8>>) -> (SpaceMouse, Sender<Receiver<Step>>) {
        let (plug, plugged) = channel();
        let sm = SpaceMouse::spawn(ScriptSource { plugged, descriptor }, Duration::from_millis(5), Duration::from_millis(5), None).unwrap();
        (sm, plug)
    }

    /// Report 1 = X Y Z, report 2 = Rx Ry Rz (signed 16 bit, ±350), report 3 = 15 buttons and a
    /// padding bit: 3Dconnexion's split layout as a descriptor (HID 1.11, 6.2.2).
    const SPLIT_DESCRIPTOR: &[u8] = &[
        0x05, 0x01, 0x09, 0x08, 0xA1, 0x01, //
        0xA1, 0x00, 0x85, 0x01, 0x16, 0xA2, 0xFE, 0x26, 0x5E, 0x01, //
        0x09, 0x30, 0x09, 0x31, 0x09, 0x32, 0x75, 0x10, 0x95, 0x03, 0x81, 0x06, 0xC0, //
        0xA1, 0x00, 0x85, 0x02, 0x09, 0x33, 0x09, 0x34, 0x09, 0x35, 0x75, 0x10, 0x95, 0x03, 0x81, 0x06, 0xC0, //
        0xA1, 0x02, 0x85, 0x03, 0x05, 0x09, 0x19, 0x01, 0x29, 0x0F, 0x15, 0x00, 0x25, 0x01, 0x75, 0x01, 0x95, 0x0F, 0x81, 0x02, //
        0x95, 0x01, 0x81, 0x03, 0xC0, 0xC0,
    ];

    fn half(id: u8, v: [i16; 3]) -> Vec<u8> {
        let mut b = vec![id];
        for a in v {
            b.extend_from_slice(&a.to_le_bytes());
        }
        b
    }

    #[test]
    fn a_described_device_is_read_through_its_descriptor() {
        let (sm, plug) = start_with(Some(SPLIT_DESCRIPTOR.to_vec()));
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        let summary = wait_for(&sm, |p| p.events.iter().find_map(|e| if let DeviceEvent::Connected(s) = e { Some(s.clone()) } else { None }));
        assert_eq!(summary.layout, LayoutSource::Descriptor);
        // The first translation waits for its rotation: one sample, never a half.
        tx.send(Step::Report(half(1, [7, 8, 9]))).unwrap();
        tx.send(Step::Report(half(2, [1, 2, 3]))).unwrap();
        let s = wait_for(&sm, |p| p.motion);
        assert_eq!((s.axes, s.sequence), ([7, 8, 9, 1, 2, 3], 1));
        tx.send(Step::Report(vec![3, 0x02, 0x00])).unwrap();
        let events = wait_for(&sm, |p| p.events.iter().any(|e| matches!(e, DeviceEvent::Buttons { .. })).then(|| p.events.clone()));
        assert!(events.iter().any(|e| matches!(e, DeviceEvent::Buttons { state: 2, changed: 2, .. })));
    }

    #[test]
    fn a_device_without_a_descriptor_is_read_through_the_fixed_format() {
        let (sm, plug) = start();
        let (_tx, rx) = channel();
        plug.send(rx).unwrap();
        let summary = wait_for(&sm, |p| p.events.iter().find_map(|e| if let DeviceEvent::Connected(s) = e { Some(s.clone()) } else { None }));
        assert_eq!(summary.layout, LayoutSource::Fixed);
    }

    /// A usable calibration: raw axis 5 - i feeds canonical axis i, rest 10, the first reversed.
    fn calibration() -> Calibration {
        use solidcraft_ui_kit::space_mouse::{AxisCalibration, Kind};
        Calibration {
            dead_zone_share: 0.0,
            kind: Kind::ReturnToCenter,
            axes: std::array::from_fn(|i| AxisCalibration { source: 5 - i, reversed: i == 0, rest: 10, dead_zone: 5, full: [300, 300] }),
        }
    }

    #[test]
    fn a_calibration_maps_the_devices_samples_until_it_is_cleared() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        let cal = calibration();
        assert!(sm.set_calibration(0x256F, 0xC652, Some(cal)));
        // At rest (the raw rest is 10 on every axis) the calibrated sample is 0.
        tx.send(Step::Report(combined([10; 6]))).unwrap();
        let s = wait_for(&sm, |p| p.motion.filter(|s| s.sequence == 1));
        assert_eq!(s.axes, [0; 6]);
        let raw = [310, 10, 10, 10, 10, 310];
        tx.send(Step::Report(combined(raw))).unwrap();
        let s = wait_for(&sm, |p| p.motion.filter(|s| s.sequence == 2));
        assert_eq!(s.axes, cal.apply(raw));
        // Raw axis 5 at full deflection is canonical X, reversed; raw axis 0 is canonical Rz.
        assert_eq!((s.axes[0], s.axes[5]), (-350, 350));
        // Cleared: the next sample is the device's own.
        assert!(sm.set_calibration(0x256F, 0xC652, None));
        tx.send(Step::Report(combined(raw))).unwrap();
        let s = wait_for(&sm, |p| p.motion.filter(|s| s.sequence == 3));
        assert_eq!(s.axes, raw);
    }

    #[test]
    fn another_devices_calibration_and_unusable_ones_change_nothing() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        assert!(sm.set_calibration(0x256F, 0xC62E, Some(calibration())));
        // Two canonical axes reading one raw axis, and a dead zone wider than the travel.
        let mut twice = calibration();
        twice.axes[1].source = twice.axes[0].source;
        let mut wide = calibration();
        wide.axes[2].dead_zone = 400;
        for bad in [twice, wide] {
            assert!(!bad.is_usable());
            assert!(!sm.set_calibration(0x256F, 0xC652, Some(bad)));
        }
        tx.send(Step::Report(combined([310, 10, 10, 10, 10, 310]))).unwrap();
        let s = wait_for(&sm, |p| p.motion);
        assert_eq!(s.axes, [310, 10, 10, 10, 10, 310]);
    }

    #[test]
    fn the_calibration_table_is_bounded() {
        let shared = Shared::default();
        for product in 0..(MAX_CALIBRATIONS as u16 + 10) {
            assert!(shared.set_calibration((1, product), Some(calibration())));
        }
        assert_eq!(locked(&shared.calibrations).len(), MAX_CALIBRATIONS);
        // The oldest went first; the newest are kept.
        assert_eq!(shared.calibrated((1, 0), [10; 6]), [10; 6]);
        assert_eq!(shared.calibrated((1, MAX_CALIBRATIONS as u16 + 9), [10; 6]), [0; 6]);
        // Setting one again replaces it rather than adding a second.
        assert!(shared.set_calibration((1, MAX_CALIBRATIONS as u16 + 9), Some(calibration())));
        assert_eq!(locked(&shared.calibrations).len(), MAX_CALIBRATIONS);
    }

    #[test]
    fn notify_fires_for_events_and_motion() {
        use std::sync::atomic::AtomicUsize;
        let count = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&count);
        let (plug, plugged) = channel();
        let notify: Notify = Box::new(move || {
            seen.fetch_add(1, Ordering::SeqCst);
        });
        let sm =
            SpaceMouse::spawn(ScriptSource { plugged, descriptor: None }, Duration::from_millis(5), Duration::from_millis(5), Some(notify)).unwrap();
        // Nothing plugged in: no calls.
        std::thread::sleep(Duration::from_millis(30));
        assert_eq!(count.load(Ordering::SeqCst), 0);
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        wait_for(&sm, |p| p.events.iter().any(|e| matches!(e, DeviceEvent::Connected(_))).then_some(()));
        // The callback runs on the reader thread after the event is queued: wait for it rather
        // than read the count at once.
        wait_until(|| count.load(Ordering::SeqCst) >= 1, "connected");
        let before = count.load(Ordering::SeqCst);
        tx.send(Step::Report(combined([5, 0, 0, 0, 0, 0]))).unwrap();
        wait_for(&sm, |p| p.motion);
        wait_until(|| count.load(Ordering::SeqCst) > before, "motion");
    }

    fn wait_until(mut done: impl FnMut() -> bool, what: &str) {
        let deadline = Instant::now() + Duration::from_secs(5);
        while !done() {
            assert!(Instant::now() < deadline, "timed out waiting for: {what}");
            std::thread::sleep(Duration::from_millis(2));
        }
    }

    fn wait_for<T>(sm: &SpaceMouse, mut check: impl FnMut(&Polled) -> Option<T>) -> T {
        let deadline = Instant::now() + Duration::from_secs(5);
        let mut seen = Polled::default();
        loop {
            let p = sm.poll();
            seen.events.extend(p.events.clone());
            let merged = Polled { motion: p.motion, events: seen.events.clone() };
            if let Some(v) = check(&merged) {
                return v;
            }
            assert!(Instant::now() < deadline, "timed out; saw {merged:?}");
            std::thread::sleep(Duration::from_millis(2));
        }
    }

    fn combined(v: [i16; 6]) -> Vec<u8> {
        let mut b = vec![1];
        for a in v {
            b.extend_from_slice(&a.to_le_bytes());
        }
        b
    }

    #[test]
    fn no_device_means_silence() {
        let (sm, _plug) = start();
        std::thread::sleep(Duration::from_millis(60));
        assert_eq!(sm.poll(), Polled::default());
    }

    #[test]
    fn plug_read_unplug_replug() {
        let (sm, plug) = start();
        let (tx1, rx1) = channel();
        plug.send(rx1).unwrap();
        wait_for(&sm, |p| p.events.iter().any(|e| matches!(e, DeviceEvent::Connected(s) if s.product_id == 0xC652)).then_some(()));

        tx1.send(Step::Report(combined([10, 20, 30, 40, 50, 60]))).unwrap();
        let s = wait_for(&sm, |p| p.motion);
        assert_eq!(s.axes, [10, 20, 30, 40, 50, 60]);

        // Unplug: the sample is dropped and a Disconnected event is queued.
        tx1.send(Step::Lose).unwrap();
        wait_for(&sm, |p| (p.events.contains(&DeviceEvent::Disconnected) && p.motion.is_none()).then_some(()));

        // Replug: a fresh port works and the sequence restarts.
        let (tx2, rx2) = channel();
        plug.send(rx2).unwrap();
        tx2.send(Step::Report(combined([1, 2, 3, 4, 5, 6]))).unwrap();
        let s = wait_for(&sm, |p| p.motion);
        assert_eq!(s.axes, [1, 2, 3, 4, 5, 6]);
        assert_eq!(s.sequence, 1);
    }

    #[test]
    fn only_the_newest_motion_sample_is_kept() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        for i in 1..=50i16 {
            tx.send(Step::Report(combined([i, 0, 0, 0, 0, 0]))).unwrap();
        }
        let s = wait_for(&sm, |p| p.motion.filter(|s| s.axes[0] == 50));
        assert_eq!(s.sequence, 50);
    }

    #[test]
    fn split_reports_and_buttons_come_through() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        let mut t = vec![1];
        t.extend_from_slice(&[7, 0, 8, 0, 9, 0]);
        let mut r = vec![2];
        r.extend_from_slice(&[1, 0, 2, 0, 3, 0]);
        // The rotation half first: it tells the decoder the device is split, so the pair that
        // follows is one sample.
        tx.send(Step::Report(r)).unwrap();
        tx.send(Step::Report(t)).unwrap();
        tx.send(Step::Report(vec![3, 0x01, 0x00])).unwrap();
        tx.send(Step::Report(vec![3, 0x00, 0x00])).unwrap();
        let events = wait_for(&sm, |p| (p.motion.is_some_and(|s| s.axes == [7, 8, 9, 1, 2, 3]) && p.events.len() >= 3).then(|| p.events.clone()));
        let buttons: Vec<(u32, u32)> =
            events.iter().filter_map(|e| if let DeviceEvent::Buttons { state, changed, .. } = e { Some((*state, *changed)) } else { None }).collect();
        assert_eq!(buttons, vec![(1, 1), (0, 1)]);
    }

    #[test]
    fn held_buttons_are_released_before_disconnected() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        tx.send(Step::Report(vec![3, 0x05, 0x00])).unwrap();
        tx.send(Step::Lose).unwrap();
        let events = wait_for(&sm, |p| p.events.contains(&DeviceEvent::Disconnected).then(|| p.events.clone()));
        let tail: Vec<_> = events
            .iter()
            .filter_map(|e| match e {
                DeviceEvent::Buttons { state, changed, .. } => Some(Some((*state, *changed))),
                DeviceEvent::Disconnected => Some(None),
                DeviceEvent::Connected(_) => None,
            })
            .collect();
        assert_eq!(tail, vec![Some((5, 5)), Some((0, 5)), None]);

        // No button held: no release event, just Disconnected.
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        tx.send(Step::Report(vec![3, 0x01, 0x00])).unwrap();
        tx.send(Step::Report(vec![3, 0x00, 0x00])).unwrap();
        tx.send(Step::Lose).unwrap();
        let events = wait_for(&sm, |p| (p.events.iter().filter(|e| **e == DeviceEvent::Disconnected).count() == 1).then(|| p.events.clone()));
        let buttons: Vec<_> = events.iter().filter_map(|e| if let DeviceEvent::Buttons { state, .. } = e { Some(*state) } else { None }).collect();
        assert_eq!(buttons, vec![1, 0]);
    }

    #[test]
    fn hostile_reports_do_not_stop_the_reader() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        for bytes in [vec![], vec![1], vec![2, 1], vec![3], vec![0xFF; 64], vec![1; 200], vec![0; 3]] {
            tx.send(Step::Report(bytes)).unwrap();
        }
        tx.send(Step::Report(combined([5, 5, 5, 5, 5, 5]))).unwrap();
        // A hostile report may itself read as motion: wait for the good one, which proves the
        // reader is still running after all of them.
        let s = wait_for(&sm, |p| p.motion.filter(|s| s.axes == [5; 6]));
        assert_eq!(s.axes, [5; 6]);
    }

    #[test]
    fn event_queue_is_bounded() {
        let shared = Shared::default();
        for i in 0..(MAX_EVENTS + 50) {
            shared.push_event(DeviceEvent::Buttons { state: i as u32, changed: 1, at: Instant::now() });
        }
        let p = shared.take();
        assert_eq!(p.events.len(), MAX_EVENTS);
        // The oldest were dropped.
        assert!(matches!(p.events[0], DeviceEvent::Buttons { state: 50, .. }));
    }

    #[test]
    fn dropping_the_handle_stops_the_thread_even_while_a_read_is_pending() {
        let (sm, plug) = start();
        let (tx, rx) = channel();
        plug.send(rx).unwrap();
        wait_for(&sm, |p| (!p.events.is_empty()).then_some(()));
        let started = Instant::now();
        drop(sm); // joins; the port is blocked waiting for a report
        assert!(started.elapsed() < Duration::from_secs(2));
        drop(tx);
    }

    #[test]
    fn stale_samples_read_as_rest() {
        let now = Instant::now();
        let s = MotionSample { axes: [100, -100, 0, 0, 0, 50], buttons: 0, at: now, sequence: 1 };
        assert_eq!(s.axes_at(now), [100, -100, 0, 0, 0, 50]);
        assert_eq!(s.axes_at(now + REST_TIMEOUT - Duration::from_millis(1)), [100, -100, 0, 0, 0, 50]);
        assert_eq!(s.axes_at(now + REST_TIMEOUT), [0; 6]);
        assert_eq!(s.axes_at(now + REST_TIMEOUT + Duration::from_millis(1)), [0; 6]);
        // A clock that appears to run backwards is not stale.
        assert_eq!(s.axes_at(now - Duration::from_secs(1)), [100, -100, 0, 0, 0, 50]);
        assert_eq!(s.normalised_at(now, 200.0), [0.5, -0.5, 0.0, 0.0, 0.0, 0.25]);
    }

    #[test]
    fn stop_signal_wakes_a_pending_future() {
        let shared = Arc::new(Shared::default());
        let s2 = Arc::clone(&shared);
        let t = std::thread::spawn(move || futures_lite::future::block_on(s2.stop_signal()));
        std::thread::sleep(Duration::from_millis(20));
        shared.request_stop();
        assert!(t.join().is_ok());
    }
}
