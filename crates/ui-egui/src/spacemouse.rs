//! 3D-mouse (SpaceMouse) navigation in the viewport: **object mode**, where the model
//! is "in your hand" and follows the cap (push right and it moves right, pull back and it comes
//! closer, twist and it turns the way the cap turns).
//!
//! Three parts, from pure to stateful:
//!
//! - [`apply`] turns one frame's [`MotionCommand`] (from `fieldcraft-spacemouse`, already
//!   multiplied by the frame time) into a camera change about a pivot. It is a pure function of
//!   the camera, the command and the pivot, so its signs, its pivot invariance and its
//!   frame-rate independence are unit-tested without a device or a window.
//! - [`Nav`] owns the device handle (`fieldcraft-spacemouse-hid`) and the [`MotionProcessor`],
//!   polls once per frame, keeps the last sample, works out `dt` and decides when the cap is
//!   active: only while the FieldCraft window has focus, with the pivot frozen for the length of
//!   a gesture.
//! - [`ModelApp::spacemouse_frame`] picks the pivot (selection centre, else the model point
//!   under the view centre, else the centre of what is drawn: the mouse orbit's fallbacks) and
//!   applies the motion before the viewport handles the mouse.
//!
//! The cap turns the model the way the mouse orbit does, by Settings › Navigation's orbit style
//! ([`Rotation`]). The turntable (the default) never rolls the view: twist turns the model about
//! the vertical, tilt forward/back pitches it, and the roll channel (tilt left/right in the
//! physical mapping) is ignored; a roll the view already has stays. With Free orbit the cap turns the model about the screen's own
//! axes, roll included, and over the poles; with *Turn around the vertical axis* the twist still
//! turns it about the vertical. Home and the standard views stand a rolled view upright again.
//!
//! Rates are per second at full deflection and sensitivity 1; they are starting points chosen
//! here (see each constant) and scaled by the user's speed settings. Pan is a fraction of the visible height, so the model crosses the screen
//! at the same speed at any zoom and in both projections; zoom is exponential in the camera
//! distance (the same factor per second near and far, perspective and orthographic). Each frame
//! zooms first and then pans by the zoomed view's height, so the pan moves the pivot a fixed
//! number of pixels per unit of command whatever the zoom does (see [`apply`]): a combined
//! pan-and-zoom gesture moves the pivot the same at 30, 60 and 144 Hz.
//!
//! Sources: the device axes are as the device reports them (crate `fieldcraft-spacemouse-hid`,
//! public HID usage tables), and their signs were checked against the reference traces in
//! `tests/fixtures/spacemouse-traces`; the navigation behaviour is designed here. No 3Dconnexion
//! SDK or driver code or documentation of its API was used.
//!
//! Desktop only: the browser build has no HID access, and this module is compiled out of it.

use std::collections::VecDeque;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, Instant};

use fieldcraft_render::{Aabb3, Camera, StandardView, Vec3};
use fieldcraft_spacemouse::{
    ButtonAction, ButtonDefaults, ButtonMap, Channels, DEFAULT_FULL_SCALE_COUNTS, MAX_BUTTON, MAX_DT, MIN_DT, MotionCommand, MotionProcessor,
    RawAxes, Settings, presses,
};
use fieldcraft_spacemouse_hid::{ButtonSet, DeviceEvent, DeviceSummary, MotionSample, SpaceMouse, buttons};
use solidcraft_ui_text::tr;

use crate::ModelApp;
use crate::spacemouse_settings::ButtonName;

/// Pan at full deflection: one visible view height per second. A design choice: fast enough to
/// move a part across the view in about a second, slow enough to place it precisely with the
/// response curve's fine range.
pub const PAN_VIEW_HEIGHTS_PER_SECOND: f64 = 1.0;

/// Zoom at full deflection: the distance changes by a factor of e² (about 7.4) per second. A
/// design choice: FieldCraft's response curve already gives full speed at full deflection, so a
/// moderate rate keeps a firm push controllable.
pub const ZOOM_E_FOLDS_PER_SECOND: f64 = 2.0;

/// Rotation at full deflection: half a turn (180°) per second. A design choice: fast enough to turn
/// a part around in two seconds, slow enough not to overshoot on small parts.
pub const ROTATE_RADIANS_PER_SECOND: f64 = PI;

/// How short of straight up or down a cap rotation leaves the pitch: the mouse orbit's limit
/// ([`Camera::orbit`]), so the cap and the mouse stop at the same pole.
const PITCH_MARGIN: f64 = 1e-4;

/// A mouse wheel event this soon after cap motion is taken for the 3Dconnexion driver's emulated
/// zoom (it sends wheel events for stray cap motion when it runs alongside) and ignored.
pub const WHEEL_QUIET: Duration = Duration::from_millis(100);

/// Button presses waiting to be acted on before the oldest are dropped: far more than a hand
/// presses between two frames, so only a hostile device reaches it.
const MAX_BUTTON_ACTIONS: usize = 64;

/// The key of the 3D mouse menu in [`crate::UiState::menu`] (the `menu` button action opens it).
pub const MENU: &str = "spacemouse";

/// The view actions the menu offers, in its order.
pub const MENU_VIEWS: [ButtonAction; 8] = [
    ButtonAction::Fit,
    ButtonAction::ViewFront,
    ButtonAction::ViewBack,
    ButtonAction::ViewTop,
    ButtonAction::ViewBottom,
    ButtonAction::ViewLeft,
    ButtonAction::ViewRight,
    ButtonAction::ViewIso,
];

/// The standard view a view action looks along, `None` for the other actions.
pub fn standard_view(a: ButtonAction) -> Option<StandardView> {
    Some(match a {
        ButtonAction::ViewFront => StandardView::Front,
        ButtonAction::ViewBack => StandardView::Back,
        ButtonAction::ViewTop => StandardView::Top,
        ButtonAction::ViewBottom => StandardView::Bottom,
        ButtonAction::ViewLeft => StandardView::Left,
        ButtonAction::ViewRight => StandardView::Right,
        ButtonAction::ViewIso => StandardView::Iso,
        _ => return None,
    })
}

/// FieldCraft's action for a job of SolidCraft's measured table. The jobs FieldCraft has no
/// action for (the roll key, and the keyboard keys Esc, Alt, Shift,
/// Ctrl, Enter, Delete, Tab and Space, which 3Dconnexion's driver types into the application) do
/// nothing by default.
fn from_measured(a: buttons::Action) -> ButtonAction {
    use buttons::Action as M;
    match a {
        M::Menu => ButtonAction::Menu,
        M::Fit => ButtonAction::Fit,
        M::ViewTop => ButtonAction::ViewTop,
        M::ViewRight => ButtonAction::ViewRight,
        M::ViewFront => ButtonAction::ViewFront,
        M::ViewBottom => ButtonAction::ViewBottom,
        M::ViewLeft => ButtonAction::ViewLeft,
        M::ViewBack => ButtonAction::ViewBack,
        M::ViewIso => ButtonAction::ViewIso,
        M::RotationLock => ButtonAction::RotationLock,
        M::Roll | M::Esc | M::Alt | M::Shift | M::Ctrl | M::Enter | M::Delete | M::Tab | M::Space => ButtonAction::None,
    }
}

/// What the buttons of the device `vendor`:`product` do by default: its measured table
/// (`solidcraft_ui_kit::space_mouse::buttons::defaults`, short presses) for a measured device, else
/// [`ButtonDefaults::GENERIC`] (button 1 the menu, button 2 fit).
pub fn device_defaults(vendor: u16, product: u16) -> ButtonDefaults {
    match buttons::defaults(vendor, product) {
        Some(table) => ButtonDefaults::from_rows(table.into_iter().map(|(n, a)| (n, from_measured(a)))),
        None => ButtonDefaults::GENERIC,
    }
}

/// The measured keys of the device `vendor`:`product` that the device layer reports (1 to
/// [`MAX_BUTTON`]), lowest first; empty for a device without a measured table.
pub fn measured_buttons(vendor: u16, product: u16) -> Vec<u8> {
    (1..=MAX_BUTTON).filter(|n| buttons::printed(vendor, product, *n).is_some()).collect()
}

/// What is printed on button `number` of the device `vendor`:`product`, or its number for a key
/// that was not measured.
pub fn button_name(vendor: u16, product: u16, number: u8) -> ButtonName {
    match buttons::printed(vendor, product, number) {
        Some(buttons::Printed::Text(text)) => ButtonName::Text(text),
        Some(buttons::Printed::Roll) => ButtonName::Roll,
        Some(buttons::Printed::Lock) => ButtonName::Lock,
        None => ButtonName::Number(number),
    }
}

/// How the cap's rotation turns the camera: Settings › Navigation's orbit style.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rotation {
    /// Yaw about the vertical and pitch short of the poles; roll is ignored and the view keeps
    /// whatever roll it has.
    Turntable,
    /// About the screen's own axes, roll included, over the poles (Free orbit). With `upright`
    /// (*Turn around the vertical axis*) the twist turns about the world's vertical instead.
    Free { upright: bool },
}

impl Rotation {
    /// The rotation the navigation settings ask for.
    pub fn of(nav: &crate::navigation::NavSettings) -> Rotation {
        if nav.free_orbit { Rotation::Free { upright: nav.free_orbit_upright } } else { Rotation::Turntable }
    }

    /// Whether the cap's roll channel moves the view.
    pub fn rolls(self) -> bool {
        matches!(self, Rotation::Free { .. })
    }
}

/// [`apply_in`] with the turntable.
pub fn apply(cam: &Camera, m: &MotionCommand, pivot: Option<Vec3>) -> Camera {
    apply_in(cam, m, pivot, Rotation::Turntable)
}

/// One frame of cap motion applied to `cam` about `pivot`, object mode: the returned camera.
///
/// In order: rotation about the pivot (with [`Rotation::Turntable`] yaw from `rot_y`, pitch from
/// `rot_x`, roll ignored; with [`Rotation::Free`] the model turns about the screen's axes by
/// `rot_x`, `rot_y` and `rot_z` as one turn, the camera turning the opposite way about the pivot), keeping the pivot's view coordinates and so its place on screen; zoom toward the
/// pivot by `exp(-zoom * ZOOM_E_FOLDS_PER_SECOND)` (pull back = larger); pan in the rotated view
/// plane, `pan_x` moving the model right and `pan_y` up, by the visible height *after* the zoom.
/// Rotation and zoom about the pivot leave its place on screen (and its depth relative to the
/// camera distance) unchanged, and the pan then moves it by exactly
/// `pan * PAN_VIEW_HEIGHTS_PER_SECOND` view heights (times `distance / depth` in perspective
/// when the pivot is off the target plane, a ratio neither step changes). The pivot's screen
/// travel is therefore a plain sum of the frames' pan commands, the same however a gesture is
/// split into frames. (Panning by the height *before* the zoom would let the next frame's zoom
/// about the pivot rescale the pan already made: a few per cent too far at 30 Hz.)
///
/// Hostile input never makes the camera unusable: a non-finite command leaves the camera as it
/// is, a non-finite pivot turns about the target, and a result that is not
/// [`Camera::is_valid`] is dropped for the camera passed in.
pub fn apply_in(cam: &Camera, m: &MotionCommand, pivot: Option<Vec3>, rotation: Rotation) -> Camera {
    if !m.to_array().iter().all(|v| v.is_finite()) || !cam.is_valid() {
        return *cam;
    }
    let pivot = pivot.filter(|p| p.is_finite());
    let mut c = *cam;
    if let Rotation::Free { upright } = rotation {
        free_turn(&mut c, m, pivot, upright);
    } else {
        turntable_turn(&mut c, m, pivot);
    }
    // Zoom toward the pivot, then pan by the zoomed view's height.
    if m.zoom != 0.0 {
        c.zoom_at((-m.zoom * ZOOM_E_FOLDS_PER_SECOND).exp(), pivot);
    }
    if m.pan_x != 0.0 || m.pan_y != 0.0 {
        let k = 2.0 * c.half_height() * PAN_VIEW_HEIGHTS_PER_SECOND;
        let (r, u, _) = c.basis();
        c.target = c.target - r * (m.pan_x * k) - u * (m.pan_y * k);
    }
    if c.is_valid() { c } else { *cam }
}

/// The free rotation: the model turns right-handed about the screen's right, up and back axes by
/// `rot_x`, `rot_y` and `rot_z` (one turn about their sum, so the frame's split between the axes
/// doesn't matter), which is the camera turning the opposite way about the pivot. With `upright`
/// the `rot_y` part turns about the world's vertical axis, first.
fn free_turn(c: &mut Camera, m: &MotionCommand, pivot: Option<Vec3>, upright: bool) {
    let k = ROTATE_RADIANS_PER_SECOND;
    if upright && m.rot_y != 0.0 {
        crate::orbit::turn(c, Vec3::Z, -m.rot_y * k, pivot);
    }
    let (r, u, b) = c.basis();
    let twist = if upright { 0.0 } else { m.rot_y };
    let about = r * (m.rot_x * k) + u * (twist * k) + b * (m.rot_z * k);
    if let Some(axis) = about.normalized() {
        crate::orbit::turn(c, axis, -about.len(), pivot);
    }
}

/// The turntable rotation: yaw from `rot_y`, pitch from `rot_x` short of the poles, about the pivot.
fn turntable_turn(c: &mut Camera, m: &MotionCommand, pivot: Option<Vec3>) {
    // Rotation. The model turning by +θ about the vertical (counter-clockwise seen from above)
    // is the eye turning by −θ about it, which is a larger yaw (`Camera::back`); the model's top
    // tipping toward the viewer (+ rot_x) is the eye rising, a larger pitch.
    let (dyaw, dpitch) = (m.rot_y * ROTATE_RADIANS_PER_SECOND, m.rot_x * ROTATE_RADIANS_PER_SECOND);
    if dyaw != 0.0 || dpitch != 0.0 {
        let before = pivot.map(|p| {
            let (r, u, b) = c.basis();
            let v = p - c.eye();
            (p, v.dot(r), v.dot(u), v.dot(b))
        });
        let lim = FRAC_PI_2 - PITCH_MARGIN;
        c.yaw = (c.yaw + dyaw) % TAU;
        c.pitch = (c.pitch + dpitch).clamp(-lim, lim);
        if let Some((p, vx, vy, vz)) = before {
            let (r, u, b) = c.basis();
            let target = p - (r * vx + u * vy + b * vz) - b * c.distance;
            if target.is_finite() {
                c.target = target;
            }
        }
    }
}

/// The cap's state across frames: the device, the motion processor, the last sample and the
/// gesture in progress. Desktop only.
pub struct Nav {
    /// The reader thread; `None` when it could not be started (or in tests).
    device: Option<SpaceMouse>,
    processor: MotionProcessor,
    /// Raw counts of a firm push ([`DEFAULT_FULL_SCALE_COUNTS`] by default).
    full_scale: f64,
    /// The newest sample seen, kept across polls (the device sends nothing at rest; a sample older
    /// than the device layer's rest timeout reads as zero).
    last: Option<MotionSample>,
    /// When the previous frame was processed.
    last_frame: Option<Instant>,
    /// Whether the previous frame ended at rest (no motion out of the processor).
    resting: bool,
    /// While at rest: when the first report since then arrived (what woke the window). Newer
    /// reports polled before the next frame do not move it, so the first frame of a gesture is
    /// timed from the wake-up.
    woke: Option<Instant>,
    /// The point the current gesture turns and zooms about, frozen until the cap is back at rest.
    pivot: Option<Vec3>,
    /// Whether the last frame's motion turned the model (the pivot marker shows).
    rotating: bool,
    /// Whether the roll channel moves the view ([`Rotation::rolls`]); off, the processor drops it.
    rolls: bool,
    /// When the cap last moved the camera (for [`WHEEL_QUIET`]).
    last_active: Option<Instant>,
    /// The device connected now.
    connected: Option<DeviceSummary>,
    /// The actions of button presses waiting to be done ([`Nav::take_actions`]), bounded.
    actions: VecDeque<ButtonAction>,
    /// The user's button choices (Settings › 3D Mouse › Buttons).
    button_map: ButtonMap,
    /// What the connected device's buttons do by default.
    button_defaults: ButtonDefaults,
    /// The buttons held down now.
    held: ButtonSet,
    /// The highest button pressed since the device connected (0 for none): the Buttons list
    /// shows every button up to it.
    highest: u8,
    /// Since when the window has had focus: a press from before (made while another application
    /// had focus, polled when this one got it back) does nothing.
    focus_since: Option<Instant>,
    /// Where the menu opens (the pointer over the viewport when the menu button was pressed).
    pub(crate) menu_at: Option<egui::Pos2>,
    /// Whether the window has focus, shared with the reader thread's wake-up so a cap used in
    /// another application does not repaint this one.
    focused: Arc<AtomicBool>,
    /// What wakes the window on a report; `None` for a detached navigator (tests).
    ctx: Option<egui::Context>,
    /// Whether the user wants the device read (Settings › 3D Mouse). Off: no reader thread.
    enabled: bool,
}

impl Nav {
    /// Start reading the device; each report wakes the UI (`ctx.request_repaint`) while the window
    /// has focus. Without a device nothing visible happens (the reader re-searches quietly).
    pub fn start(ctx: &egui::Context) -> Nav {
        let mut nav = Nav::off(ctx);
        nav.set_enabled(true);
        nav
    }

    /// A navigator that reads no device until [`Nav::set_enabled`] (or [`Nav::configure`])
    /// switches it on.
    pub fn off(ctx: &egui::Context) -> Nav {
        Nav { ctx: Some(ctx.clone()), enabled: false, ..Nav::detached(Arc::new(AtomicBool::new(true))) }
    }

    /// Whether the device is read.
    pub fn enabled(&self) -> bool {
        self.enabled
    }

    /// The device reader was asked to start and could not (a window's navigator only: a
    /// detached one has no reader to start).
    pub fn start_failed(&self) -> bool {
        self.enabled && self.ctx.is_some() && self.device.is_none()
    }

    /// Open the device (`true`) or close it (`false`, the reader thread stops and no device stays
    /// open). Closing also ends the gesture in progress and forgets the device's last sample and
    /// button edges, so switching back on starts from rest.
    pub fn set_enabled(&mut self, on: bool) {
        // Switching on again retries a reader that could not be started.
        if on == self.enabled && !(on && self.start_failed()) {
            return;
        }
        self.enabled = on;
        self.device = None;
        self.connected = None;
        self.last = None;
        // No device: the generic button defaults, as for a disconnect.
        self.device_changed(None);
        self.processor.reset();
        self.resting = true;
        self.woke = None;
        self.last_active = None;
        self.rotating = false;
        self.pivot = None;
        if let (true, Some(ctx)) = (on, &self.ctx) {
            let (ctx, wake_focused) = (ctx.clone(), Arc::clone(&self.focused));
            self.device = SpaceMouse::start_with_notify(move || {
                if wake_focused.load(Ordering::Relaxed) {
                    ctx.request_repaint();
                }
            })
            .map_err(|e| log::warn!("3D mouse: the device reader did not start: {e}"))
            .ok();
        }
    }

    /// Take the user's settings: on or off, the full scale and the motion settings. The motion
    /// settings apply from the next frame without a jump (the smoothing state is kept).
    pub fn configure(&mut self, prefs: &fieldcraft_spacemouse::DevicePrefs) {
        self.button_map = prefs.buttons;
        self.set_full_scale(prefs.full_scale);
        self.set_settings(prefs.motion);
        self.set_enabled(prefs.enabled);
    }

    /// Whether the cap's roll moves the view ([`Rotation::rolls`]: Free orbit). Off, the roll
    /// channel is dropped before the dominant-axis choice, as the turntable cannot show it.
    pub fn set_rolls(&mut self, rolls: bool) {
        if self.rolls != rolls {
            self.rolls = rolls;
            self.processor.set_unsupported_channels(unsupported(rolls));
        }
    }

    /// The six device axes as they read now (`[tx, ty, tz, rx, ry, rz]`, 1.0 = a firm push), for
    /// the live meter; all zero at rest, when the reading is stale, or when the device is off.
    pub fn live_axes(&self, now: Instant) -> [f64; 6] {
        match (self.enabled, self.last) {
            (true, Some(s)) => s.normalised_at(now, self.full_scale),
            _ => [0.0; 6],
        }
    }

    /// A navigator with no device behind it: samples come in through [`Nav::step`].
    fn detached(focused: Arc<AtomicBool>) -> Nav {
        Nav {
            ctx: None,
            enabled: true,
            device: None,
            processor: turntable_processor(),
            full_scale: DEFAULT_FULL_SCALE_COUNTS,
            last: None,
            last_frame: None,
            resting: true,
            woke: None,
            pivot: None,
            rotating: false,
            rolls: false,
            last_active: None,
            connected: None,
            actions: VecDeque::new(),
            button_map: ButtonMap::EMPTY,
            button_defaults: ButtonDefaults::GENERIC,
            held: ButtonSet::EMPTY,
            highest: 0,
            focus_since: None,
            menu_at: None,
            focused,
        }
    }

    /// The motion settings in effect.
    pub fn settings(&self) -> &Settings {
        self.processor.settings()
    }

    /// Replace the motion settings (sanitised by the processor); they apply from the next frame
    /// without a jump.
    pub fn set_settings(&mut self, settings: Settings) {
        self.processor.set_settings(settings);
    }

    /// Raw counts that read as full deflection.
    pub fn full_scale(&self) -> f64 {
        self.full_scale
    }

    /// Set the counts that read as full deflection; a non-finite or non-positive value restores
    /// the default.
    pub fn set_full_scale(&mut self, counts: f64) {
        self.full_scale = if counts.is_finite() && counts > 0.0 { counts } else { DEFAULT_FULL_SCALE_COUNTS };
    }

    /// The device connected now, if any.
    pub fn device(&self) -> Option<&DeviceSummary> {
        self.connected.as_ref()
    }

    /// The actions of the buttons pressed since the last call, oldest first (a button whose action
    /// is nothing leaves none).
    pub fn take_actions(&mut self) -> Vec<ButtonAction> {
        self.actions.drain(..).collect()
    }

    /// What the connected device's buttons do by default ([`ButtonDefaults::GENERIC`] with no
    /// device).
    pub fn button_defaults(&self) -> &ButtonDefaults {
        &self.button_defaults
    }

    /// The buttons held down now.
    pub fn held(&self) -> ButtonSet {
        self.held
    }

    /// The highest button pressed since the device connected, 0 for none.
    pub fn highest_pressed(&self) -> u8 {
        self.highest
    }

    /// The window got (`true`) or lost focus at `now`.
    fn focus(&mut self, focused: bool, now: Instant) {
        match (focused, self.focus_since) {
            (true, None) => self.focus_since = Some(now),
            (false, _) => self.focus_since = None,
            (true, Some(_)) => {}
        }
    }

    /// A button event: `state` the buttons down now, `changed` those that changed, `at` when it
    /// arrived. Each press (not a release, not a button held on) queues its button's action
    /// once, in button order, while the window has had focus since before `at`.
    fn button_event(&mut self, state: u32, changed: u32, at: Instant) {
        self.held = ButtonSet::from_mask(state);
        let focused = self.focus_since.is_some_and(|since| at >= since);
        for n in presses(state, changed) {
            self.highest = self.highest.max(n);
            let action = self.button_map.action(n, &self.button_defaults);
            if !focused || action == ButtonAction::None {
                continue;
            }
            if self.actions.len() >= MAX_BUTTON_ACTIONS {
                self.actions.pop_front();
            }
            self.actions.push_back(action);
        }
    }

    /// A device connected (`Some`, with its vendor and product id) or went away: its buttons'
    /// defaults, and nothing held, pressed or waiting from the previous one.
    fn device_changed(&mut self, ids: Option<(u16, u16)>) {
        self.forget_buttons();
        self.button_defaults = ids.map_or(ButtonDefaults::GENERIC, |(v, p)| device_defaults(v, p));
    }

    fn forget_buttons(&mut self) {
        self.actions.clear();
        self.held = ButtonSet::EMPTY;
        self.highest = 0;
    }

    /// The pivot of the gesture in progress (drawn as the orbit marker while the cap rotates).
    pub fn pivot(&self) -> Option<Vec3> {
        self.pivot
    }

    /// Another document was opened: the gesture's pivot was a point of the old one.
    pub(crate) fn document_replaced(&mut self) {
        self.pivot = None;
    }

    /// Keep `sample` as the newest; at rest, the first one since is what woke the window.
    fn note_report(&mut self, sample: MotionSample) {
        if self.resting && self.woke.is_none() {
            self.woke = Some(sample.at);
        }
        self.last = Some(sample);
    }

    /// Whether a mouse wheel event now is probably the driver's emulation of cap motion.
    pub fn wheel_blocked(&self, now: Instant) -> bool {
        self.last_active.is_some_and(|t| now.saturating_duration_since(t) < WHEEL_QUIET)
    }

    /// Read the device's news: the newest sample and the queued events.
    fn poll(&mut self) {
        let Some(device) = &self.device else { return };
        let polled = device.poll();
        for e in polled.events {
            match e {
                DeviceEvent::Connected(s) => {
                    self.device_changed(Some((s.vendor_id, s.product_id)));
                    self.connected = Some(s);
                }
                DeviceEvent::Disconnected => {
                    self.device_changed(None);
                    self.connected = None;
                    self.last = None;
                    self.processor.reset();
                    // The gesture ends with the device: a device connected before the next frame
                    // starts its own, about a new pivot.
                    self.resting = true;
                    self.woke = None;
                    self.rotating = false;
                    self.pivot = None;
                    self.last_active = None;
                }
                DeviceEvent::Buttons { state, changed, at } => self.button_event(state, changed, at),
            }
        }
        if let Some(m) = polled.motion {
            self.note_report(m);
        }
    }

    /// One frame: the motion to apply now, or `None` at rest. `sample` replaces the kept one when
    /// given. Out of focus the cap does nothing and the gesture ends (the smoothing starts from
    /// rest on return). The frame time is measured from the previous frame, or, when the cap was
    /// at rest, from the report that woke the window, so a gesture does not start with a jump
    /// for the time the window slept. A frame too soon after that ([`MIN_DT`]) changes nothing,
    /// so it is measured again on the next frame.
    fn step(&mut self, sample: Option<MotionSample>, now: Instant, focused: bool) -> Option<MotionCommand> {
        self.focused.store(focused, Ordering::Relaxed);
        if !self.enabled {
            return None;
        }
        if let Some(s) = sample {
            self.note_report(s);
        }
        let report = self.woke.or(self.last.map(|s| s.at));
        let since = match (self.resting, report, self.last_frame) {
            (true, Some(report), Some(frame)) => Some(report.max(frame)),
            (true, report, frame) => report.or(frame),
            (false, _, frame) => frame,
        };
        let dt = since.map_or(0.0, |t| now.saturating_duration_since(t).as_secs_f64()).min(MAX_DT);
        if focused && dt < MIN_DT {
            return None;
        }
        self.last_frame = Some(now);
        self.woke = None;
        if !focused {
            self.processor.reset();
            self.resting = true;
            self.rotating = false;
            self.pivot = None;
            return None;
        }
        // A report from before the window (or the view) last got focus moved the cap for another
        // application: only reports since count.
        let raw = self
            .last
            .filter(|s| self.focus_since.is_none_or(|since| s.at >= since))
            .map_or(RawAxes::ZERO, |s| RawAxes::from_array(s.normalised_at(now, self.full_scale)));
        // Roll the view does not show (the turntable): the processor drops it before the
        // dominant-axis choice ([`Nav::set_rolls`]), so it neither moves the view, keeps the
        // gesture alive, nor suppresses a motion the view can show.
        let m = self.processor.process(raw, dt);
        self.resting = m.is_zero();
        self.rotating = m.rot_x != 0.0 || m.rot_y != 0.0 || m.rot_z != 0.0;
        if self.resting {
            self.pivot = None;
            return None;
        }
        Some(m)
    }
}

/// A motion processor for the turntable camera, which does not roll: the roll channel always
/// comes out 0 and its device axis takes no part in the dominant-axis choice (a pure tilt in
/// Strongest mode would otherwise win and leave nothing to move).
fn turntable_processor() -> MotionProcessor {
    let mut p = MotionProcessor::default();
    p.set_unsupported_channels(unsupported(false));
    p
}

/// The channels the processor drops: roll unless the view rolls.
fn unsupported(rolls: bool) -> Channels<bool> {
    Channels { rot_z: !rolls, ..Channels::splat(false) }
}

impl ModelApp {
    /// Navigate with a 3D mouse from now on, with the user's settings (the desktop app calls it
    /// once, after [`ModelApp::with_services`] loaded the preferences; tests and the browser never
    /// do). With the 3D mouse switched off in Settings no device is opened until it is switched on.
    pub fn with_spacemouse(mut self, ctx: &egui::Context) -> Self {
        let mut nav = Nav::off(ctx);
        nav.configure(&self.prefs.spacemouse);
        self.spacemouse = Some(nav);
        self
    }

    /// The 3D mouse's navigator, when the app reads one (its settings come from
    /// [`ModelApp::set_spacemouse_prefs`]).
    pub fn spacemouse(&mut self) -> Option<&mut Nav> {
        self.spacemouse.as_mut()
    }

    /// Where the pivot marker goes while the cap turns the model.
    pub(crate) fn spacemouse_marker(&self) -> Option<Vec3> {
        self.spacemouse.as_ref().filter(|n| n.rotating).and_then(Nav::pivot)
    }

    /// Whether a wheel event now is to be ignored as the driver's emulated zoom of cap motion.
    pub(crate) fn spacemouse_wheel_blocked(&self) -> bool {
        self.spacemouse.as_ref().is_some_and(|n| n.wheel_blocked(Instant::now()))
    }

    /// The point the cap's gesture turns about: the centre of the selection, else the model point
    /// under the centre of the view, else the centre of what is drawn (the target when nothing
    /// is).
    pub(crate) fn spacemouse_pivot(&mut self) -> Vec3 {
        if let Some(c) = self.selection_centre() {
            return c;
        }
        let centre = self.viewport.rect.map(|r| r.center());
        centre.and_then(|c| self.surface_point(c)).unwrap_or_else(|| self.drawn_centre())
    }

    /// The centre of the bounds of what the selection highlights (`None` with nothing selected or
    /// nothing of it drawn).
    fn selection_centre(&mut self) -> Option<Vec3> {
        if self.pick.selection.is_empty() {
            return None;
        }
        let items: Vec<_> = self.pick.selection.items().iter().cloned().collect();
        let marks = self.with_picker(|p| p.items_overlay(&items, fieldcraft_render::Rgb(0, 0, 0)));
        let mut b = Aabb3::EMPTY;
        for t in &marks.tris {
            t.p.iter().for_each(|p| b.add(*p));
        }
        for l in &marks.lines {
            b.add(l.a);
            b.add(l.b);
        }
        for p in &marks.points {
            b.add(p.p);
        }
        let c = b.center();
        (!b.is_empty() && c.is_finite()).then_some(c)
    }

    /// This frame's cap motion, applied before the mouse: polls the device, and while the cap is
    /// deflected, the window has focus and no mouse drag is navigating, moves the camera about
    /// the gesture's pivot, drops a framing still waiting (as a navigation does) and asks for the
    /// next frame. At rest it asks for nothing: the device's next report wakes the window.
    pub(crate) fn spacemouse_frame(&mut self, ctx: &egui::Context) {
        let focused = ctx.input(|i| i.focused);
        let now = Instant::now();
        if let Some(nav) = self.spacemouse.as_mut() {
            nav.focus(focused, now);
            nav.poll();
        }
        // The menu opens at the pointer when it is over the viewport, else in the view's centre.
        let at = ctx.pointer_hover_pos().filter(|p| self.viewport.rect.is_some_and(|r| r.contains(*p)));
        self.spacemouse_buttons(at);
        if self.spacemouse_step(None, now, focused) {
            ctx.request_repaint();
        }
    }

    /// A frame without the viewport (the start page covers the workspace): the cap and its buttons
    /// do nothing, so the navigator counts as unfocused, its queued reports are read and dropped,
    /// and a press made now cannot act once the workspace is back.
    pub(crate) fn spacemouse_idle(&mut self) {
        let Some(nav) = self.spacemouse.as_mut() else { return };
        nav.focus(false, Instant::now());
        nav.poll();
        let _ = nav.take_actions();
    }

    /// Do what the buttons pressed since the last frame do, in order; a menu opens at `at` (the
    /// view's centre for `None`).
    fn spacemouse_buttons(&mut self, at: Option<egui::Pos2>) {
        let Some(nav) = self.spacemouse.as_mut() else { return };
        for action in nav.take_actions() {
            self.spacemouse_action(action, at);
        }
    }

    /// Do a button's `action`: frame the view, look along a standard view (both through
    /// [`ModelApp::fit_view`] and [`ModelApp::set_view`], as the View menu does), switch a lock
    /// (kept in the settings like a change on the 3D Mouse page), or open the 3D mouse menu at `at`,
    /// or close it when it is open. Only a device button reaches this: no command opens the menu.
    pub(crate) fn spacemouse_action(&mut self, action: ButtonAction, at: Option<egui::Pos2>) {
        if let Some(v) = standard_view(action) {
            self.set_view(v);
            return;
        }
        match action {
            ButtonAction::Fit => self.fit_view(),
            ButtonAction::Menu if self.ui.menu.as_deref() == Some(MENU) => self.ui.menu = None,
            ButtonAction::Menu => {
                if let Some(nav) = self.spacemouse.as_mut() {
                    nav.menu_at = at;
                }
                self.ui.menu = Some(MENU.to_string());
            }
            ButtonAction::RotationLock | ButtonAction::PanLock => {
                let mut p = *self.spacemouse_prefs();
                p.motion.lock = action.toggled_lock(p.motion.lock);
                self.set_spacemouse_prefs(p);
            }
            _ => {}
        }
    }

    /// [`ModelApp::spacemouse_frame`] without the window: returns whether the cap is moving (the
    /// next frame is needed).
    fn spacemouse_step(&mut self, sample: Option<MotionSample>, now: Instant, focused: bool) -> bool {
        let rotation = Rotation::of(&self.ui.navigation);
        let Some(nav) = self.spacemouse.as_mut() else { return false };
        nav.set_rolls(rotation.rolls());
        let Some(m) = nav.step(sample, now, focused) else { return false };
        // A mouse drag that navigates wins; the cap's smoothing runs on so nothing jumps after. A
        // drag that does nothing to the camera (a button the preset leaves free) leaves the cap be.
        if self.viewport.drag.is_some_and(|d| d.mode.is_some()) {
            return true;
        }
        // A document just opened: its home view comes first (`apply_reframe`, once the viewport
        // has something to frame), so a gesture still running from the last document cannot
        // cancel it and leave the new model out of view. The cap moves the new view from the
        // next frame on. A routine pending framing (fit, off-screen check) is still dropped below.
        if self.reframe == Some(crate::framing::Reframe::Home) {
            return true;
        }
        let pivot = match nav.pivot {
            Some(p) => p,
            None => {
                let p = self.spacemouse_pivot();
                if let Some(nav) = self.spacemouse.as_mut() {
                    nav.pivot = Some(p);
                }
                p
            }
        };
        self.reframe = None;
        self.viewport.recheck = 0;
        self.cam = apply_in(&self.cam, &m, Some(pivot), rotation);
        // Only a cap motion that moved the camera holds off the driver's emulated wheel.
        if let Some(nav) = self.spacemouse.as_mut() {
            nav.last_active = Some(now);
        }
        true
    }
}

/// The 3D mouse menu, while a device's menu button has it open: the view actions (fit and the
/// seven standard views), the two locks (the one on is marked) and the 3D Mouse settings. The
/// kit's menu: a click on a row does it and closes the menu, as do a click outside, Escape and
/// the menu button again. Its rows are `menu:spacemouse:<action>` in the widget registry.
pub(crate) fn menu(app: &mut ModelApp, ui: &egui::Ui) {
    if app.ui.menu.as_deref() != Some(MENU) {
        return;
    }
    let at = app.spacemouse.as_ref().and_then(|n| n.menu_at).or_else(|| app.viewport.rect.map(|r| r.center())).unwrap_or(egui::Pos2::ZERO);
    let anchor = egui::Rect::from_min_size(at, egui::Vec2::ZERO);
    crate::frame::menu(app, ui, MENU, anchor, |app, ui| {
        crate::frame::menu_heading(ui, tr("ui.mouse3d_menu"));
        for action in MENU_VIEWS {
            let label = tr(crate::spacemouse_settings::action_label(action));
            if crate::frame::menu_row(ui, &format!("{MENU}:{}", action.id()), label, None, true).clicked() {
                app.spacemouse_action(action, None);
            }
        }
        crate::frame::menu_separator(ui);
        let lock = app.spacemouse_prefs().motion.lock;
        for action in [ButtonAction::RotationLock, ButtonAction::PanLock] {
            let label = tr(crate::spacemouse_settings::action_label(action));
            let on = (action.lock() == Some(lock)).then(|| tr("ui.mouse3d_menu_on"));
            if crate::frame::menu_row(ui, &format!("{MENU}:{}", action.id()), label, on, true).clicked() {
                app.spacemouse_action(action, None);
            }
        }
        crate::frame::menu_separator(ui);
        if crate::frame::menu_row(ui, &format!("{MENU}:settings"), tr("ui.mouse3d_menu_settings"), None, true).clicked() {
            app.open_settings_page("mouse3d");
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_render::StandardView;
    use fieldcraft_spacemouse::SmoothingSettings;

    const W: f64 = 800.0;
    const H: f64 = 600.0;
    const RADIUS: f64 = 10.0;

    fn screen(c: &Camera, p: Vec3) -> (f64, f64, f64) {
        c.to_screen(p, W, H, RADIUS).unwrap()
    }

    /// Cameras in every standard view, in perspective and orthographic, aimed at the origin.
    fn cameras() -> Vec<Camera> {
        let mut out = Vec::new();
        for v in StandardView::ALL {
            for fov in [0.0, 0.6] {
                let mut c = Camera { target: Vec3::ZERO, distance: 20.0, fov, ..Camera::default() };
                c.set_view(v);
                out.push(c);
            }
        }
        out
    }

    fn cmd(i: usize, v: f64) -> MotionCommand {
        let mut a = [0.0; 6];
        a[i] = v;
        let [pan_x, pan_y, zoom, rot_x, rot_y, rot_z] = a;
        MotionCommand { pan_x, pan_y, zoom, rot_x, rot_y, rot_z }
    }

    /// Raw counts of full deflection at the default full scale.
    const FULL: i16 = DEFAULT_FULL_SCALE_COUNTS as i16;

    /// A device sample (raw counts; [`FULL`] is full deflection) that arrived a millisecond
    /// before the frame at `frame`.
    fn sample(axes: [i16; 6], frame: Instant) -> MotionSample {
        MotionSample { axes, buttons: 0, at: frame - Duration::from_millis(1), sequence: 1 }
    }

    #[test]
    fn push_right_moves_the_model_right() {
        for c in cameras() {
            let (x0, y0, _) = screen(&c, Vec3::ZERO);
            let after = apply(&c, &cmd(0, 0.1), Some(Vec3::ZERO));
            let (x1, y1, _) = screen(&after, Vec3::ZERO);
            assert!(x1 > x0 + 1.0 && (y1 - y0).abs() < 1e-6, "{c:?}: {x0} -> {x1}");
        }
    }

    #[test]
    fn lift_moves_the_model_up() {
        for c in cameras() {
            let (x0, y0, _) = screen(&c, Vec3::ZERO);
            let after = apply(&c, &cmd(1, 0.1), Some(Vec3::ZERO));
            let (x1, y1, _) = screen(&after, Vec3::ZERO);
            // Screen y grows downward.
            assert!(y1 < y0 - 1.0 && (x1 - x0).abs() < 1e-6, "{c:?}: {y0} -> {y1}");
        }
    }

    #[test]
    fn pull_back_enlarges_and_push_forward_shrinks() {
        let size = |c: &Camera| {
            let (r, u, _) = c.basis();
            let (a, b) = (screen(c, r + u), screen(c, -r - u));
            ((a.0 - b.0).powi(2) + (a.1 - b.1).powi(2)).sqrt()
        };
        for c in cameras() {
            let s0 = size(&c);
            assert!(size(&apply(&c, &cmd(2, 0.1), Some(Vec3::ZERO))) > s0 * 1.1, "pull back {c:?}");
            assert!(size(&apply(&c, &cmd(2, -0.1), Some(Vec3::ZERO))) < s0 / 1.1, "push forward {c:?}");
        }
    }

    #[test]
    fn twist_clockwise_turns_the_model_clockwise_from_above() {
        // Clockwise seen from above (looking down −Z) takes +X toward −Y. A clockwise twist
        // gives rot_y < 0 (the physical mapping), so the model point at +X must end up nearer −Y
        // in the camera's frame: its position relative to the camera turned clockwise.
        for c in cameras().into_iter().filter(|c| c.pitch.abs() < 1.0) {
            let after = apply(&c, &cmd(4, -0.1), Some(Vec3::ZERO));
            // Where the point +X now appears is where, in the old camera, the point R(+X) would
            // appear: undo the camera's turn by expressing the point in each camera's frame.
            let local = |cam: &Camera, p: Vec3| {
                let (r, _, b) = cam.basis();
                let v = p - cam.target;
                (v.dot(r), v.dot(b))
            };
            let (x0, z0) = local(&c, Vec3::X);
            let (x1, z1) = local(&after, Vec3::X);
            // In the camera's horizontal plane (right, toward the viewer), seen from above, a
            // clockwise turn is a negative angle: cross(before, after) along up is negative.
            let turn = x0 * z1 - z0 * x1;
            assert!(turn > 0.05, "{c:?}: ({x0}, {z0}) -> ({x1}, {z1})");
        }
    }

    #[test]
    fn tilt_forward_tips_the_top_away() {
        for c in cameras().into_iter().filter(|c| c.pitch.abs() < 1.0) {
            let top = Vec3::Z;
            let toward = |cam: &Camera| (top - cam.target).dot(cam.back());
            let after = apply(&c, &cmd(3, -0.1), Some(Vec3::ZERO));
            assert!(toward(&after) < toward(&c) - 0.05, "{c:?}");
            // Tilting back brings it toward the viewer.
            let back = apply(&c, &cmd(3, 0.1), Some(Vec3::ZERO));
            assert!(toward(&back) > toward(&c) + 0.05, "{c:?}");
        }
    }

    #[test]
    fn the_pivot_stays_put_on_screen_while_turning_and_zooming() {
        let pivot = Vec3::new(3.0, -2.0, 1.5);
        for c in cameras() {
            let (x0, y0, _) = screen(&c, pivot);
            for m in [
                MotionCommand { rot_x: 0.2, rot_y: -0.3, ..MotionCommand::ZERO },
                MotionCommand { zoom: 0.4, ..MotionCommand::ZERO },
                MotionCommand { zoom: -0.4, rot_x: -0.1, rot_y: 0.25, ..MotionCommand::ZERO },
            ] {
                let mut cam = c;
                for _ in 0..30 {
                    cam = apply(&cam, &m, Some(pivot));
                }
                let (x1, y1, _) = screen(&cam, pivot);
                assert!((x1 - x0).abs() < 1e-6 && (y1 - y0).abs() < 1e-6, "{c:?} {m:?}: ({x0}, {y0}) -> ({x1}, {y1})");
            }
        }
    }

    #[test]
    fn pan_crosses_the_screen_at_the_same_speed_at_any_distance() {
        for fov in [0.0, 0.6] {
            let mut moved = Vec::new();
            for distance in [0.01, 1.0, 20.0, 5000.0] {
                let c = Camera { target: Vec3::ZERO, distance, fov, ..Camera::default() };
                let (x0, _, _) = c.to_screen(Vec3::ZERO, W, H, distance).unwrap();
                let after = apply(&c, &cmd(0, 0.1), None);
                let (x1, _, _) = after.to_screen(Vec3::ZERO, W, H, distance).unwrap();
                moved.push(x1 - x0);
            }
            // 0.1 s at full deflection: a tenth of the view height.
            for m in &moved {
                assert!((m - 0.1 * H * PAN_VIEW_HEIGHTS_PER_SECOND).abs() < 1e-6, "fov {fov}: {moved:?}");
            }
        }
    }

    #[test]
    fn zoom_is_the_same_factor_in_both_projections_and_stops_at_the_limits() {
        for fov in [0.0, 0.6] {
            let c = Camera { distance: 10.0, fov, ..Camera::default() };
            let after = apply(&c, &cmd(2, 0.5), None);
            assert!((after.distance - 10.0 * (-0.5 * ZOOM_E_FOLDS_PER_SECOND).exp()).abs() < 1e-12);
            let mut near = c;
            let mut far = c;
            for _ in 0..1000 {
                near = apply(&near, &cmd(2, 1.0), None);
                far = apply(&far, &cmd(2, -1.0), None);
            }
            assert_eq!(near.distance, fieldcraft_render::Orientation::DISTANCE.0);
            assert_eq!(far.distance, fieldcraft_render::Orientation::DISTANCE.1);
            assert!(near.is_valid() && far.is_valid());
        }
    }

    #[test]
    fn pitch_stops_at_the_mouse_orbits_pole() {
        let mut c = Camera::default();
        for _ in 0..100 {
            c = apply(&c, &cmd(3, 0.5), Some(Vec3::new(1.0, 1.0, 1.0)));
        }
        assert_eq!(c.pitch, FRAC_PI_2 - 1e-4);
        let mut mouse = Camera::default();
        mouse.orbit(0.0, 1e6);
        assert_eq!(mouse.pitch, c.pitch, "the same pole as the mouse orbit");
        assert!(c.is_valid());
    }

    /// On an upright, level view the free rotation turns the model like the turntable (to first
    /// order): the same way for each of tilt and twist, and the pivot keeps its place on screen.
    #[test]
    fn the_free_rotation_turns_like_the_turntable_on_a_level_view() {
        let c = Camera { target: Vec3::new(0.2, -0.1, 0.3), yaw: 0.4, pitch: 0.0, distance: 3.0, ..Camera::default() };
        let pivot = Vec3::new(0.5, 0.2, 0.1);
        for upright in [false, true] {
            for i in [3, 4] {
                for v in [-0.01, 0.01] {
                    let table = apply(&c, &cmd(i, v), Some(pivot));
                    let free = apply_in(&c, &cmd(i, v), Some(pivot), Rotation::Free { upright });
                    assert!((free.back() - table.back()).len() < 1e-3, "{i} {v}: {:?} {:?}", free.back(), table.back());
                    assert!((free.frame_coords(pivot) - c.frame_coords(pivot)).len() < 1e-9, "the pivot stays");
                }
            }
        }
    }

    /// With the free rotation the roll channel rolls the view: the model turns counter-clockwise
    /// on screen for a positive roll (right-handed about the line of sight), about the pivot.
    #[test]
    fn the_free_rotation_rolls_the_view() {
        let c = Camera { distance: 3.0, ..Camera::default() };
        let pivot = Vec3::new(0.3, 0.1, -0.2);
        let after = apply_in(&c, &cmd(5, 0.1), Some(pivot), Rotation::Free { upright: false });
        assert!(after.roll != 0.0, "{after:?}");
        assert!((after.back() - c.back()).len() < 1e-12, "the line of sight stays");
        assert!((after.frame_coords(pivot) - c.frame_coords(pivot)).len() < 1e-9, "the pivot stays");
        // A point to the right of the pivot on screen moves up.
        let (r, _, _) = c.basis();
        let p = pivot + r * 0.5;
        assert!(after.frame_coords(p).y > c.frame_coords(p).y + 1e-3);
        // The turntable ignores it.
        assert_eq!(apply(&c, &cmd(5, 0.1), Some(pivot)), c);
    }

    /// The free rotation goes over the pole, where the turntable stops short of it.
    #[test]
    fn the_free_rotation_tips_over_the_pole() {
        let mut free = Camera { distance: 3.0, ..Camera::default() };
        let mut table = free;
        // Half a turn in all (50 × 0.02 × π rad), from the default view's pitch.
        for _ in 0..50 {
            free = apply_in(&free, &cmd(3, 0.02), Some(Vec3::ZERO), Rotation::Free { upright: false });
            table = apply(&table, &cmd(3, 0.02), Some(Vec3::ZERO));
            assert!(free.is_valid());
        }
        assert!(table.pitch < FRAC_PI_2, "the turntable stops at the pole");
        let (_, up, _) = free.basis();
        assert!(up.z < 0.0, "past the pole the view is upside down: {free:?}");
    }

    /// The navigator drops the roll only while the view cannot show it.
    #[test]
    fn the_roll_channel_follows_the_orbit_style() {
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        nav.set_rolls(true);
        let t0 = Instant::now();
        let at = t0 + Duration::from_millis(16);
        let m = nav.step(Some(sample([0, 0, 0, 0, -FULL, 0], at)), at, true).expect("a tilt right rolls");
        assert!(m.rot_z != 0.0 && m.rot_x == 0.0 && m.rot_y == 0.0, "{m:?}");
        assert!(nav.rotating, "the pivot marker shows while it rolls");
        nav.set_rolls(false);
        let at = at + Duration::from_millis(16);
        assert!(nav.step(Some(sample([0, 0, 0, 0, -FULL, 0], at)), at, true).is_none_or(|m| m.rot_z == 0.0));
    }

    /// In the app, Settings › Navigation's Free orbit lets the cap roll the view, and Home stands
    /// it upright again.
    #[test]
    fn with_free_orbit_the_cap_rolls_the_view_and_home_unrolls_it() {
        let mut app = app_with_block();
        let t0 = Instant::now();
        let at = t0 + Duration::from_millis(16);
        assert!(!app.spacemouse_step(Some(sample([0, 0, 0, 0, -FULL, 0], at)), at, true), "the turntable ignores a pure tilt right");
        assert_eq!(app.cam.roll, 0.0);
        app.ui.navigation.free_orbit = true;
        let mut at = at;
        for _ in 0..5 {
            at += Duration::from_millis(16);
            assert!(app.spacemouse_step(Some(sample([0, 0, 0, 0, -FULL, 0], at)), at, true));
        }
        assert!(app.cam.roll.abs() > 1e-3, "rolled: {:?}", app.cam);
        app.set_view(StandardView::Iso);
        assert_eq!(app.cam.roll, 0.0, "a standard view stands it upright");
    }

    #[test]
    fn roll_is_ignored_by_the_turntable_camera() {
        let c = Camera::default();
        assert_eq!(apply(&c, &cmd(5, 0.7), Some(Vec3::X)), c);
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        let t0 = Instant::now();
        // A pure tilt right (device ry) is roll in the physical mapping: no motion at all.
        let s = sample([0, 0, 0, 0, -FULL, 0], t0);
        assert!(nav.step(Some(s), t0 + Duration::from_millis(16), true).is_none());
    }

    #[test]
    fn hostile_commands_and_cameras_leave_a_usable_camera() {
        let c = Camera::default();
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e300, -1e300] {
            for i in 0..6 {
                let after = apply(&c, &cmd(i, v), Some(Vec3::ZERO));
                assert!(after.is_valid(), "axis {i} = {v}: {after:?}");
            }
            let after = apply(&c, &cmd(0, 0.1), Some(Vec3::new(v, 0.0, 0.0)));
            assert!(after.is_valid(), "pivot {v}");
        }
        let broken = Camera { distance: f64::NAN, ..Camera::default() };
        assert!(apply(&broken, &cmd(0, 0.1), None).distance.is_nan(), "an invalid camera is left alone");
        let tiny = Camera { distance: fieldcraft_render::Orientation::DISTANCE.0, ..Camera::default() };
        assert!(apply(&tiny, &MotionCommand { pan_x: 1.0, zoom: 1.0, rot_y: 1.0, ..MotionCommand::ZERO }, None).is_valid());
    }

    /// Frame times for `seconds` at `hz`, jittered by up to `jitter` (a fraction), summing to
    /// `seconds` exactly.
    fn frames(seconds: f64, hz: f64, jitter: f64) -> Vec<f64> {
        let (mut t, mut seed, mut out) = (0.0, 7_u64, Vec::new());
        while t < seconds {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = (seed >> 33) as f64 / f64::from(1u32 << 31) * 2.0 - 1.0;
            let dt = ((1.0 + u * jitter) / hz).min(seconds - t);
            t += dt;
            out.push(dt);
        }
        out
    }

    /// The pivot the frame-rate runs turn about: off the target, so its depth is not the camera
    /// distance.
    const RUN_PIVOT: Vec3 = Vec3::new(1.0, 2.0, 0.5);

    /// The camera after `seconds` of a held deflection, through the real processor at `hz` with
    /// frame times jittered by up to `jitter` (a fraction), and the release after it.
    fn run(start: Camera, raw: RawAxes, seconds: f64, hz: f64, jitter: f64) -> Camera {
        let mut p = MotionProcessor::default();
        let mut c = start;
        for dt in frames(seconds, hz, jitter) {
            c = apply(&c, &p.process(raw, dt), Some(RUN_PIVOT));
        }
        // Then the release, so the smoothing tail is integrated too.
        for _ in 0..(2.0 * hz) as usize {
            c = apply(&c, &p.process(RawAxes::ZERO, 1.0 / hz), Some(RUN_PIVOT));
        }
        c
    }

    /// The largest distance on screen, in pixels, between where `a` and `b` show the pivot and
    /// two other model points (`None` when one is off screen or behind the eye).
    fn screen_error(a: &Camera, b: &Camera) -> Option<f64> {
        [RUN_PIVOT, RUN_PIVOT + Vec3::new(0.5, -0.5, 0.3), RUN_PIVOT + Vec3::new(-0.4, 0.2, -0.6)]
            .into_iter()
            .map(|p| {
                let (x0, y0, _) = a.to_screen(p, W, H, RADIUS)?;
                let (x1, y1, _) = b.to_screen(p, W, H, RADIUS)?;
                Some(((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt())
            })
            .try_fold(0.0_f64, |m, e| Some(m.max(e?)))
    }

    #[test]
    fn the_result_does_not_depend_on_the_frame_rate() {
        let gestures = [
            RawAxes { tx: 0.8, ..RawAxes::ZERO },
            RawAxes { ty: 0.7, ..RawAxes::ZERO },
            RawAxes { rz: 0.6, rx: -0.4, ..RawAxes::ZERO },
            // Everything at once: pan, zoom and both rotations.
            RawAxes { tx: 0.5, ty: -0.6, tz: -0.4, rx: 0.3, ry: 0.0, rz: -0.5 },
        ];
        for fov in [0.0, 0.6] {
            let start = Camera { distance: 20.0, fov, ..Camera::default() };
            for raw in gestures {
                let reference = run(start, raw, 1.0, 1000.0, 0.0);
                // How far the gesture moved the model on screen: the yardstick for the error.
                let moved = screen_error(&start, &reference).unwrap();
                for (hz, jitter) in [(30.0, 0.0), (60.0, 0.0), (144.0, 0.0), (60.0, 0.3), (144.0, 0.3)] {
                    let c = run(start, raw, 1.0, hz, jitter);
                    let error = screen_error(&reference, &c).unwrap();
                    let distance = (c.distance / reference.distance - 1.0).abs();
                    let angles = (c.yaw - reference.yaw).abs() + (c.pitch - reference.pitch).abs();
                    assert!(
                        error < 0.01 * moved.max(0.1 * H) && distance < 0.01 && angles < 0.01,
                        "fov {fov}, {raw:?} at {hz} Hz ±{jitter}: {error:.3} px of {moved:.1} px, distance {distance:e}, angles {angles:e}"
                    );
                }
            }
        }
    }

    /// Full pan and full zoom-in together for a second: the pivot travels exactly one view height
    /// (600 px; in perspective times distance / depth for a pivot off the target plane) however the
    /// second is cut into frames, in both projections.
    #[test]
    fn pan_while_zooming_moves_the_pivot_the_same_at_any_frame_rate() {
        for fov in [0.0, 0.6] {
            for pivot in [Vec3::ZERO, Vec3::new(1.0, 2.0, 0.5)] {
                let start = Camera { distance: 20.0, fov, ..Camera::default() };
                let (x0, y0, _) = start.to_screen(pivot, W, H, RADIUS).unwrap();
                let depth = (pivot - start.eye()).dot(-start.back());
                let expected = H * PAN_VIEW_HEIGHTS_PER_SECOND * if fov > 0.0 { start.distance / depth } else { 1.0 };
                for (hz, jitter) in [(30.0, 0.0), (60.0, 0.0), (144.0, 0.0), (1000.0, 0.0), (60.0, 0.3), (144.0, 0.3)] {
                    let mut c = start;
                    for dt in frames(1.0, hz, jitter) {
                        c = apply(&c, &MotionCommand { pan_x: dt, zoom: dt, ..MotionCommand::ZERO }, Some(pivot));
                    }
                    let (x1, y1, _) = c.to_screen(pivot, W, H, RADIUS).unwrap();
                    let moved = ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
                    assert!((moved / expected - 1.0).abs() < 0.01, "fov {fov} pivot {pivot:?} at {hz} Hz ±{jitter}: {moved} px, expected {expected}");
                    assert!((c.distance / (start.distance * (-ZOOM_E_FOLDS_PER_SECOND).exp()) - 1.0).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn a_resting_cap_never_moves_the_camera() {
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        let t0 = Instant::now();
        for i in 1..600 {
            assert!(nav.step(None, t0 + Duration::from_millis(16 * i), true).is_none());
        }
        // A sample older than the device's rest timeout reads as rest.
        let stale = sample([FULL, 0, 0, 0, 0, 0], t0);
        assert!(nav.step(Some(stale), t0 + Duration::from_secs(20), true).is_none());
    }

    #[test]
    fn out_of_focus_the_cap_does_nothing_and_starts_from_rest_again() {
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        let t0 = Instant::now();
        let mut at = t0;
        for _ in 0..10 {
            at += Duration::from_millis(16);
            assert!(nav.step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true).is_some());
        }
        at += Duration::from_millis(16);
        assert!(nav.step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, false).is_none());
        assert!(!nav.focused.load(Ordering::Relaxed), "the reader's wake-up stops repainting");
        assert!(nav.pivot.is_none());
        // Back in focus, the smoothing starts over: the first frame moves less than a settled one.
        at += Duration::from_millis(16);
        let first = nav.step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true).unwrap();
        let mut settled = first;
        for _ in 0..30 {
            at += Duration::from_millis(16);
            settled = nav.step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true).unwrap();
        }
        assert!(first.pan_x < settled.pan_x * 0.9, "{first:?} vs {settled:?}");
    }

    #[test]
    fn a_gesture_after_sleep_starts_without_a_jump() {
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        let t0 = Instant::now();
        assert!(nav.step(None, t0, true).is_none());
        // The window slept 5 s; a report arrives and wakes it 1 ms later.
        let at = t0 + Duration::from_secs(5);
        let m = nav.step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true);
        let mut fresh = MotionProcessor::default();
        let expected = fresh.process(RawAxes { tx: 1.0, ..RawAxes::ZERO }, 0.001);
        assert_eq!(m, Some(expected), "integrated over the 1 ms since the report, not the 5 s asleep");
        // A frame at the very instant of the report changes nothing and loses no time.
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        let s = MotionSample { axes: [FULL, 0, 0, 0, 0, 0], buttons: 0, at, sequence: 1 };
        assert!(nav.step(Some(s), at, true).is_none());
        assert_eq!(nav.step(None, at + Duration::from_millis(1), true), Some(expected));
    }

    #[test]
    fn wheel_is_ignored_just_after_cap_motion() {
        let mut app = app_with_block();
        let t0 = Instant::now();
        let blocked = |app: &ModelApp, at| app.spacemouse.as_ref().is_some_and(|n| n.wheel_blocked(at));
        assert!(!blocked(&app, t0));
        let at = t0 + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([0, FULL, 0, 0, 0, 0], at)), at, true));
        assert!(blocked(&app, at + Duration::from_millis(50)));
        assert!(!blocked(&app, at + WHEEL_QUIET + Duration::from_millis(1)));
    }

    /// While a mouse drag navigates, the cap does not move the camera, so the wheel is not held
    /// off either.
    #[test]
    fn a_cap_held_during_a_mouse_drag_leaves_the_wheel_alone() {
        let mut app = app_with_block();
        app.viewport.drag = Some(crate::Drag {
            button: crate::navigation::NavButton::Left,
            mode: Some(crate::NavMode::Orbit),
            on_model: false,
            pivot: None,
            about: None,
            flip: false,
            roll: false,
        });
        let at = Instant::now() + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([0, FULL, 0, 0, 0, 0], at)), at, true));
        assert!(!app.spacemouse.as_ref().is_some_and(|n| n.wheel_blocked(at + Duration::from_millis(10))));
    }

    fn app_with_block() -> ModelApp {
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("mesh.block", serde_json::json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Iso);
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        nav.set_settings(Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() });
        app.spacemouse = Some(nav);
        app
    }

    #[test]
    fn the_pivot_is_the_selection_else_the_point_under_the_centre_else_the_drawn_centre() {
        let mut app = app_with_block();
        // The view centre looks at the block: the pivot is on its surface.
        let p = app.spacemouse_pivot();
        let under = app.surface_point(egui::pos2(400.0, 300.0)).unwrap();
        assert!(p.dist(under) < 1e-12);
        // Panned off the model: the centre of what is drawn.
        app.cam.target = app.cam.target + app.cam.basis().0 * 1.0;
        assert!(app.surface_point(egui::pos2(400.0, 300.0)).is_none());
        let drawn = app.drawn_centre();
        assert!(app.spacemouse_pivot().dist(drawn) < 1e-12);
        // A selected element: its centre.
        app.select([crate::selection::Item::Element(1)], crate::selection::Mode::Replace);
        let c = app.spacemouse_pivot();
        assert!(c.dist(drawn) > 1e-4, "the selection, not the drawn centre: {c:?}");
    }

    #[test]
    fn the_pivot_is_frozen_for_a_gesture_and_picked_again_after_rest() {
        let mut app = app_with_block();
        let t0 = Instant::now();
        let mut at = t0;
        let twist = |at| sample([0, 0, 0, 0, 0, FULL], at);
        at += Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(twist(at)), at, true));
        let first = app.spacemouse.as_ref().and_then(Nav::pivot).unwrap();
        let (x0, y0, _) = screen_of(&app, first);
        for _ in 0..30 {
            at += Duration::from_millis(16);
            assert!(app.spacemouse_step(Some(twist(at)), at, true));
            assert_eq!(app.spacemouse.as_ref().and_then(Nav::pivot), Some(first), "frozen while deflected");
        }
        let (x1, y1, _) = screen_of(&app, first);
        assert!((x1 - x0).abs() < 1e-6 && (y1 - y0).abs() < 1e-6, "the pivot stays put on screen");
        // Released: rest (no smoothing tail with smoothing off) ends the gesture.
        at += Duration::from_millis(16);
        assert!(!app.spacemouse_step(Some(sample([0; 6], at)), at, true));
        assert!(app.spacemouse.as_ref().and_then(Nav::pivot).is_none());
    }

    fn screen_of(app: &ModelApp, p: Vec3) -> (f64, f64, f64) {
        app.cam.to_screen(p, 800.0, 600.0, 10.0).unwrap()
    }

    #[test]
    fn a_mouse_drag_wins_over_the_cap_and_an_active_cap_drops_a_pending_framing() {
        let mut app = app_with_block();
        let t0 = Instant::now();
        let drag = crate::Drag {
            button: crate::navigation::NavButton::Left,
            mode: Some(crate::NavMode::Orbit),
            on_model: false,
            pivot: None,
            about: None,
            flip: false,
            roll: false,
        };
        app.viewport.drag = Some(drag);
        let before = app.cam;
        let at = t0 + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true), "still moving: keep repainting");
        assert_eq!(app.cam, before, "the mouse drag navigates alone");
        // A held button that does nothing to the camera (a right drag in Blender) leaves the cap be.
        app.viewport.drag = Some(crate::Drag { mode: None, ..drag });
        let at = at + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true));
        assert_ne!(app.cam, before, "the cap moves the view");
        app.viewport.drag = None;
        app.reframe = Some(crate::framing::Reframe::Fit);
        let before = app.cam;
        let at = at + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true));
        assert_ne!(app.cam, before, "the cap moves the view and the framing is dropped");
        assert!(app.reframe.is_none());
    }

    #[test]
    fn a_gesture_running_when_a_document_opens_waits_for_its_home_view() {
        let mut app = app_with_block();
        let t0 = Instant::now();
        let before = app.cam;
        app.reframe = Some(crate::framing::Reframe::Home);
        let at = t0 + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true), "still moving: keep repainting");
        assert_eq!(app.cam, before, "the cap waits for the home view");
        assert_eq!(app.reframe, Some(crate::framing::Reframe::Home), "the home view is not cancelled");
        app.apply_reframe();
        assert!(app.reframe.is_none());
        let framed = app.cam;
        let at = at + Duration::from_millis(16);
        assert!(app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true));
        assert_ne!(app.cam, framed, "then the cap moves the new view");
    }

    #[test]
    fn without_a_device_nothing_happens() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let before = app.cam;
        assert!(!app.spacemouse_step(None, Instant::now(), true));
        assert!(!app.spacemouse_wheel_blocked());
        assert_eq!(app.cam, before);
    }

    const WIRELESS: (u16, u16) = (0x256f, 0xc652);
    const ENTERPRISE: (u16, u16) = (0x256f, 0xc633);
    const PRO: (u16, u16) = (0x046d, 0xc62b);

    /// A navigator reading the device `ids`, focused since `since`.
    fn nav_on(ids: (u16, u16), since: Instant) -> Nav {
        let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
        nav.device_changed(Some(ids));
        nav.connected = Some(DeviceSummary { name: "test".into(), vendor_id: ids.0, product_id: ids.1, layout: Default::default() });
        nav.focus(true, since);
        nav
    }

    #[test]
    fn switching_the_reader_off_restores_the_generic_button_defaults() {
        let mut nav = nav_on(ENTERPRISE, Instant::now());
        assert_ne!(*nav.button_defaults(), ButtonDefaults::GENERIC);
        nav.set_enabled(false);
        assert_eq!(*nav.button_defaults(), ButtonDefaults::GENERIC);
    }

    #[test]
    fn a_gesture_is_timed_from_the_report_that_woke_the_window() {
        let t0 = Instant::now();
        let woke = MotionSample { axes: [FULL, 0, 0, 0, 0, 0], buttons: 0, at: t0, sequence: 1 };
        let newer = MotionSample { at: t0 + Duration::from_millis(12), sequence: 2, ..woke };
        let frame = t0 + Duration::from_millis(16);
        let fresh = || {
            let mut nav = Nav::detached(Arc::new(AtomicBool::new(true)));
            nav.set_settings(Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() });
            nav
        };
        let mut one = fresh();
        let a = one.step(Some(woke), frame, true);
        // A newer report polled before the frame does not shorten the first frame's time.
        let mut two = fresh();
        two.note_report(woke);
        let b = two.step(Some(newer), frame, true);
        assert!(a.is_some());
        assert_eq!(a.map(|m| m.pan_x), b.map(|m| m.pan_x));
    }

    /// The two-button SpaceMouse Wireless (no measured table): button 1 opens the menu, button 2
    /// fits, each press acts once, holding and releasing do nothing.
    #[test]
    fn a_two_button_device_presses_menu_and_fit_once_per_press() {
        let t0 = Instant::now();
        assert_eq!(device_defaults(WIRELESS.0, WIRELESS.1), ButtonDefaults::GENERIC);
        assert!(measured_buttons(WIRELESS.0, WIRELESS.1).is_empty());
        assert_eq!(button_name(WIRELESS.0, WIRELESS.1, 1), ButtonName::Number(1));
        let mut nav = nav_on(WIRELESS, t0);
        let at = t0 + Duration::from_millis(10);
        nav.button_event(0b01, 0b01, at); // left down
        nav.button_event(0b01, 0b00, at); // still held: a repeat report
        nav.button_event(0b00, 0b01, at); // left up
        nav.button_event(0b10, 0b10, at); // right down
        assert!(nav.held().contains(2) && !nav.held().contains(1));
        nav.button_event(0b11, 0b01, at); // left down while right is held
        assert_eq!(nav.take_actions(), [ButtonAction::Menu, ButtonAction::Fit, ButtonAction::Menu]);
        assert!(nav.take_actions().is_empty(), "taken once");
        assert_eq!(nav.highest_pressed(), 2);
        // The user's choice wins over the default; `none` does nothing.
        let mut prefs = fieldcraft_spacemouse::DevicePrefs::default();
        prefs.buttons.set(1, Some(ButtonAction::ViewTop)).unwrap();
        prefs.buttons.set(2, Some(ButtonAction::None)).unwrap();
        nav.configure(&prefs);
        nav.button_event(0b11, 0b11, at);
        assert_eq!(nav.take_actions(), [ButtonAction::ViewTop]);
    }

    /// A press made while another application had focus (polled when FieldCraft gets it back)
    /// does nothing; nor does one while out of focus.
    #[test]
    fn presses_out_of_focus_do_nothing() {
        let t0 = Instant::now();
        let mut nav = nav_on(WIRELESS, t0 + Duration::from_secs(1));
        nav.button_event(1, 1, t0);
        assert!(nav.take_actions().is_empty(), "pressed before the window had focus");
        nav.focus(false, t0 + Duration::from_secs(2));
        nav.button_event(2, 2, t0 + Duration::from_secs(3));
        assert!(nav.take_actions().is_empty(), "pressed out of focus");
        nav.focus(true, t0 + Duration::from_secs(4));
        nav.button_event(0, 2, t0 + Duration::from_secs(5));
        nav.button_event(1, 1, t0 + Duration::from_secs(5));
        assert_eq!(nav.take_actions(), [ButtonAction::Menu]);
        // A hostile device flooding presses cannot grow the queue.
        for _ in 0..1000 {
            nav.button_event(u32::MAX, u32::MAX, t0 + Duration::from_secs(6));
            nav.button_event(0, u32::MAX, t0 + Duration::from_secs(6));
        }
        assert_eq!(nav.take_actions().len(), MAX_BUTTON_ACTIONS);
        // A new device starts from nothing.
        nav.button_event(1, 1, t0 + Duration::from_secs(7));
        nav.device_changed(None);
        assert!(nav.take_actions().is_empty() && nav.held().is_empty() && nav.highest_pressed() == 0);
    }

    /// Many-button devices take SolidCraft's measured defaults: the Enterprise's T, R, F and ISO
    /// keys give their views, the padlock the rotation lock, roll and the keyboard keys nothing,
    /// and its keys past 32 are not listed (the device layer reads 32).
    #[test]
    fn measured_devices_take_their_defaults_and_names() {
        let d = device_defaults(ENTERPRISE.0, ENTERPRISE.1);
        let expect = [
            (1, ButtonAction::Menu),
            (2, ButtonAction::Fit),
            (3, ButtonAction::ViewTop),
            (5, ButtonAction::ViewRight),
            (6, ButtonAction::ViewFront),
            (9, ButtonAction::None),
            (11, ButtonAction::ViewIso),
            (13, ButtonAction::None),
            (23, ButtonAction::None),
            (27, ButtonAction::RotationLock),
        ];
        for (n, a) in expect {
            assert_eq!(d.get(n), a, "button {n}");
        }
        let keys = measured_buttons(ENTERPRISE.0, ENTERPRISE.1);
        assert_eq!(keys.first(), Some(&1));
        assert_eq!(keys.last(), Some(&27));
        assert!(keys.contains(&22) && !keys.contains(&4));
        assert_eq!(button_name(ENTERPRISE.0, ENTERPRISE.1, 3), ButtonName::Text("T"));
        assert_eq!(button_name(ENTERPRISE.0, ENTERPRISE.1, 9), ButtonName::Roll);
        assert_eq!(button_name(ENTERPRISE.0, ENTERPRISE.1, 27), ButtonName::Lock);
        assert_eq!(button_name(ENTERPRISE.0, ENTERPRISE.1, 4), ButtonName::Number(4));
        let pro = device_defaults(PRO.0, PRO.1);
        assert_eq!(
            (pro.get(1), pro.get(2), pro.get(6), pro.get(11)),
            (ButtonAction::Menu, ButtonAction::Fit, ButtonAction::ViewFront, ButtonAction::None)
        );
        // Pressing the Enterprise's F and ISO keys gives those views.
        let t0 = Instant::now();
        let mut nav = nav_on(ENTERPRISE, t0);
        nav.button_event((1 << 5) | (1 << 10), (1 << 5) | (1 << 10), t0);
        nav.button_event(1 << 31, 1 << 31, t0);
        assert_eq!(nav.take_actions(), [ButtonAction::ViewFront, ButtonAction::ViewIso]);
        assert_eq!(nav.highest_pressed(), 32);
    }

    /// The Buttons list: two rows for a two-button device, a row per measured key for an
    /// Enterprise, more as higher buttons are pressed; names, held state and choices shown.
    #[test]
    fn the_buttons_list_follows_the_device() {
        let t0 = Instant::now();
        let mut app = app_with_nav();
        let rows = app.spacemouse_button_rows();
        assert_eq!(rows.iter().map(|r| (r.number, r.action)).collect::<Vec<_>>(), [(1, ButtonAction::Menu), (2, ButtonAction::Fit)]);
        app.spacemouse = Some(nav_on(WIRELESS, t0));
        assert_eq!(app.spacemouse_button_rows().len(), 2);
        if let Some(nav) = app.spacemouse.as_mut() {
            nav.button_event(1 << 4, 1 << 4, t0);
        }
        let rows = app.spacemouse_button_rows();
        assert_eq!(rows.iter().map(|r| r.number).collect::<Vec<_>>(), [1, 2, 3, 4, 5], "up to the highest pressed");
        assert!(rows[4].held && !rows[0].held);
        crate::theme::install_look();
        assert_eq!(rows[4].name.shown(), "Button 5");
        app.spacemouse = Some(nav_on(ENTERPRISE, t0));
        let mut prefs = *app.spacemouse_prefs();
        prefs.buttons.set(30, Some(ButtonAction::PanLock)).unwrap();
        app.set_spacemouse_prefs(prefs);
        let rows = app.spacemouse_button_rows();
        let numbers: Vec<u8> = rows.iter().map(|r| r.number).collect();
        assert_eq!(numbers, [1, 2, 3, 5, 6, 9, 11, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 30]);
        assert_eq!(rows[2].name.shown(), "T");
        assert_eq!(rows.last().map(|r| (r.action, r.default)), Some((ButtonAction::PanLock, ButtonAction::None)));
        let inspect = crate::spacemouse_settings::describe(&app);
        assert_eq!(inspect["buttons"][2], serde_json::json!({"button": 3, "name": "T", "action": "view_top", "default": "view_top", "held": false}));
    }

    /// Fit and the standard views go through the View menu's paths; the menu button opens the
    /// menu and closes it again; the locks switch and are kept like a settings change.
    #[test]
    fn button_actions_do_what_the_view_menu_does() {
        let mut app = app_with_block();
        app.spacemouse = Some(Nav::detached(Arc::new(AtomicBool::new(true))));
        for (action, view) in
            [(ButtonAction::ViewTop, StandardView::Top), (ButtonAction::ViewIso, StandardView::Iso), (ButtonAction::ViewLeft, StandardView::Left)]
        {
            app.spacemouse_action(action, None);
            let mine = app.cam;
            app.set_view(view);
            assert_eq!(mine, app.cam, "{action:?}");
        }
        app.cam.distance *= 9.0;
        let before = app.cam;
        app.spacemouse_action(ButtonAction::Fit, None);
        let mine = app.cam;
        assert_ne!(mine, before, "fit frames the model again");
        app.cam = before;
        app.fit_view();
        assert_eq!(app.cam, mine, "fit is fit_view");
        // The menu.
        assert_eq!(app.ui.menu, None);
        let at = egui::pos2(100.0, 80.0);
        app.spacemouse_action(ButtonAction::Menu, Some(at));
        assert_eq!(app.ui.menu.as_deref(), Some(MENU));
        assert_eq!(app.spacemouse.as_ref().unwrap().menu_at, Some(at));
        app.spacemouse_action(ButtonAction::Menu, None);
        assert_eq!(app.ui.menu, None, "the menu button closes it again");
        // The locks.
        use fieldcraft_spacemouse::MotionLock;
        app.spacemouse_action(ButtonAction::RotationLock, None);
        assert_eq!(app.spacemouse_prefs().motion.lock, MotionLock::RotationOnly);
        assert_eq!(app.session.spacemouse.motion.lock, MotionLock::RotationOnly, "the commands see it");
        app.spacemouse_action(ButtonAction::PanLock, None);
        assert_eq!(app.spacemouse_prefs().motion.lock, MotionLock::PanOnly);
        app.spacemouse_action(ButtonAction::PanLock, None);
        assert_eq!(app.spacemouse_prefs().motion.lock, MotionLock::None);
        // Nothing does nothing.
        let (cam, menu) = (app.cam, app.ui.menu.clone());
        app.spacemouse_action(ButtonAction::None, None);
        assert_eq!((app.cam, app.ui.menu.clone()), (cam, menu));
        // A choice made by command reaches the navigator.
        app.session.execute("view.spacemouse.button.set", &serde_json::json!({"button": 1, "action": "view_back"})).unwrap();
        app.sync_spacemouse();
        let nav = app.spacemouse.as_mut().unwrap();
        let t0 = Instant::now();
        nav.focus(true, t0);
        nav.button_event(1, 1, t0);
        assert_eq!(nav.take_actions(), [ButtonAction::ViewBack]);
    }

    /// The menu offers fit and every standard view, each one once.
    #[test]
    fn the_menu_offers_fit_and_every_standard_view() {
        assert_eq!(MENU_VIEWS[0], ButtonAction::Fit);
        let views: Vec<StandardView> = MENU_VIEWS.iter().filter_map(|a| standard_view(*a)).collect();
        assert_eq!(views.len(), StandardView::ALL.len());
        for v in StandardView::ALL {
            assert!(views.contains(&v), "{v:?}");
        }
    }

    fn app_with_nav() -> ModelApp {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.spacemouse = Some(Nav::detached(Arc::new(AtomicBool::new(true))));
        app
    }

    /// Settings › 3D Mouse and `view.spacemouse.set` reach the navigator at once: the motion
    /// settings, the full scale and the switch.
    #[test]
    fn settings_apply_to_the_navigator_live() {
        let mut app = app_with_nav();
        let mut p = fieldcraft_spacemouse::DevicePrefs { full_scale: 500.0, ..Default::default() };
        p.motion.speed = 2.0;
        p.motion.invert.zoom = true;
        app.set_spacemouse_prefs(p);
        let nav = app.spacemouse.as_ref().unwrap();
        assert_eq!((nav.settings().speed, nav.settings().invert.zoom, nav.full_scale()), (2.0, true, 500.0));
        // A command's change is picked up by the frame's sync.
        app.session.execute("view.spacemouse.set", &serde_json::json!({"curve": 0.8, "full_scale": 250})).unwrap();
        app.sync_spacemouse();
        let nav = app.spacemouse.as_ref().unwrap();
        assert_eq!((nav.settings().curve, nav.full_scale(), nav.settings().speed), (0.8, 250.0, 2.0));
        assert_eq!(app.spacemouse_prefs().motion.curve, 0.8, "and kept in the preferences");
        // Hostile values that reach the session some other way are repaired, never applied as they are.
        app.session.spacemouse.motion.speed = f64::NAN;
        app.session.spacemouse.full_scale = -1.0;
        app.sync_spacemouse();
        let nav = app.spacemouse.as_ref().unwrap();
        assert_eq!((nav.settings().speed, nav.full_scale()), (1.0, 50.0));
        assert_eq!(app.session.spacemouse, *app.spacemouse_prefs(), "the session holds what is in effect");
    }

    /// A change while the cap is held continues from the motion already under way: the smoothing
    /// state is kept, so doubling the speed doubles the next frame's motion instead of restarting
    /// it from rest.
    #[test]
    fn a_change_while_moving_does_not_jump() {
        let mut app = app_with_nav();
        let t0 = Instant::now();
        let dt = Duration::from_millis(16);
        let mut last = None;
        for i in 1..=30 {
            let at = t0 + dt * i;
            last = app.spacemouse.as_mut().unwrap().step(Some(sample([FULL / 2, 0, 0, 0, 0, 0], at)), at, true);
        }
        let before = last.unwrap().pan_x;
        let mut p = *app.spacemouse_prefs();
        p.motion.speed = 2.0;
        app.set_spacemouse_prefs(p);
        let at = t0 + dt * 31;
        let after = app.spacemouse.as_mut().unwrap().step(Some(sample([FULL / 2, 0, 0, 0, 0, 0], at)), at, true).unwrap().pan_x;
        let ratio = after / before;
        assert!((ratio - 2.0).abs() < 0.02, "doubling the speed doubles the motion at once: {before} -> {after}");
    }

    /// Switched off, the navigator reads nothing and moves nothing; switched on again it starts
    /// from rest.
    #[test]
    fn switched_off_the_cap_does_nothing() {
        let mut app = app_with_nav();
        let at = Instant::now() + Duration::from_millis(16);
        let p = fieldcraft_spacemouse::DevicePrefs { enabled: false, ..Default::default() };
        app.set_spacemouse_prefs(p);
        assert!(!app.spacemouse.as_ref().unwrap().enabled());
        let before = app.cam;
        assert!(!app.spacemouse_step(Some(sample([FULL, 0, 0, 0, 0, 0], at)), at, true));
        assert_eq!(app.cam, before);
        assert_eq!(app.spacemouse.as_ref().unwrap().live_axes(at), [0.0; 6]);
        assert_eq!(app.spacemouse_status(), crate::spacemouse_settings::DeviceStatus::Off);
        app.set_spacemouse_prefs(fieldcraft_spacemouse::DevicePrefs::default());
        let nav = app.spacemouse.as_mut().unwrap();
        assert!(nav.enabled() && nav.last.is_none() && nav.pivot.is_none());
        assert_eq!(app.spacemouse_status(), crate::spacemouse_settings::DeviceStatus::Searching);
        // The meter reads the newest sample, normalised by the full scale.
        let nav = app.spacemouse.as_mut().unwrap();
        nav.last = Some(sample([FULL, 0, -FULL / 2, 0, 0, 0], at));
        assert_eq!(nav.live_axes(at), [1.0, 0.0, -0.5, 0.0, 0.0, 0.0]);
    }
}
