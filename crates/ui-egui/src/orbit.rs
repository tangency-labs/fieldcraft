//! How an orbit drag turns the camera: the turntable orbit, the free orbit (over the poles,
//! keeping the roll), the roll about the line of sight, and standing a rolled view upright again
//! as it orbits. A turn rotates the camera's right, up and back axes ([`Camera::basis`]) and reads
//! yaw, pitch and roll back from the turned axes, so the view can pass a pole; the point the turn
//! keeps still on screen is placed with [`Camera::place`].
//!
//! The settings that choose between them are SolidCraft's Navigation preferences
//! ([`crate::navigation::NavSettings`]): Free orbit, Turn around the vertical axis, Orbiting
//! stands a rolled view upright, and the Roll key.

use fieldcraft_render::{Camera, Vec3};

/// Radians a point of pointer travel turns the view: the turntable orbit's rate
/// (`Camera::orbit`), so every orbit style turns at the same rate.
const RADIANS_PER_POINT: f64 = 0.008;

/// Pointer travel (points) over which an upside-down view stands upright in an upright orbit: a
/// half turn (π) takes this far.
const UNROLL_TRAVEL: f64 = 240.0;

/// Pointer travel (points) from the roll's centre inside which a roll drag turns nothing: so
/// close, a step of a few points would swing the view wildly.
pub const ROLL_DEAD_ZONE: f64 = 12.0;

/// The orbit style of one drag.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Style {
    /// Yaw about Z and pitch short of the poles.
    Turntable {
        /// A rolled view stands upright as the pointer moves (Orbiting stands a rolled view
        /// upright); off, it keeps its roll.
        unroll: bool,
    },
    /// Over the poles without a limit, keeping the roll.
    Free {
        /// Sideways turns about the world's vertical axis (Turn around the vertical axis); off,
        /// the view turns about the screen's own axes.
        upright: bool,
        /// With `upright`, the pointer is read through the view's roll.
        through_roll: bool,
    },
}

/// `v` turned by `angle` about the unit `axis` (Rodrigues).
fn rotated(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (s, c) = angle.sin_cos();
    v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// Turn `cam`'s axes by `angle` about the unit `axis`, then keep `pivot` (when there is one) still
/// on screen. A turn that comes back with an angle that isn't finite leaves the camera as it was.
/// The 3D mouse's free rotation turns the camera this way too ([`crate::spacemouse::apply_in`]).
pub(crate) fn turn(cam: &mut Camera, axis: Vec3, angle: f64, pivot: Option<Vec3>) {
    if !(angle.is_finite() && axis.is_finite()) {
        return;
    }
    let (right, _, back) = cam.basis();
    let (right, back) = (rotated(right, axis, angle), rotated(back, axis, angle));
    set_axes(cam, right, back, pivot);
}

/// Give `cam` the orientation whose right and back axes are `right` and `back`: yaw and pitch from
/// the back axis, the roll from where `right` lies against the unrolled right and up axes. The pole
/// keeps its yaw. Anything not finite leaves the camera as it was.
fn set_axes(cam: &mut Camera, right: Vec3, back: Vec3, pivot: Option<Vec3>) {
    let (Some(back), Some(right)) = (back.normalized(), right.normalized()) else { return };
    let keep = pivot.filter(|p| p.is_finite()).map(|p| (p, cam.frame_coords(p)));
    let flat = back.x.hypot(back.y);
    let mut turned = *cam;
    turned.pitch = back.z.clamp(-1.0, 1.0).asin();
    // Under the square root of the rounding unit the yaw from `atan2` has lost its digits: pole.
    if flat > f64::EPSILON.sqrt() {
        turned.yaw = (-back.x).atan2(-back.y);
    }
    // The unrolled right and up axes of the new yaw and pitch.
    let unrolled = Camera { roll: 0.0, ..turned };
    let (right0, up0, _) = unrolled.basis();
    turned.roll = right.dot(up0).atan2(right.dot(right0));
    if turned.yaw.is_finite() && turned.pitch.is_finite() && turned.roll.is_finite() {
        *cam = turned;
        if let Some((p, coords)) = keep {
            cam.place(p, coords);
        }
    }
}

/// The roll in (−π, π].
fn wrapped(roll: f64) -> f64 {
    let pi = std::f64::consts::PI;
    pi - (pi - roll).rem_euclid(std::f64::consts::TAU)
}

/// A pointer step read through the view's `roll`, so it goes on screen the way the pointer went.
fn through(roll: f64, dx: f64, dy: f64) -> (f64, f64) {
    let (sin, cos) = roll.sin_cos();
    (dx * cos + dy * sin, dy * cos - dx * sin)
}

/// Turn `cam` by a pointer step `(dx, dy)` in points in `style`, about `pivot` (kept still on
/// screen), or about the target. The model follows the pointer.
pub fn orbit(cam: &mut Camera, style: Style, pivot: Option<Vec3>, dx: f64, dy: f64) {
    if !(dx.is_finite() && dy.is_finite()) || (dx == 0.0 && dy == 0.0) {
        return;
    }
    let (right, up, _) = cam.basis();
    match style {
        Style::Free { upright: true, through_roll } => {
            // Sideways about the world's vertical axis, up and down about the view's right axis.
            let (dx, dy) = if through_roll { through(wrapped(cam.roll), dx, dy) } else { (dx, dy) };
            turn(cam, Vec3::Z, -dx * RADIANS_PER_POINT, pivot);
            let (right, _, _) = cam.basis();
            turn(cam, right, -dy * RADIANS_PER_POINT, pivot);
        }
        Style::Free { upright: false, .. } => {
            // About the screen's own axes: the turn's axis is the pointer step turned a quarter.
            let about = right * -dy + up * -dx;
            if let Some(axis) = about.normalized() {
                turn(cam, axis, about.len() * RADIANS_PER_POINT, pivot);
            }
        }
        Style::Turntable { unroll } => {
            let roll = wrapped(cam.roll);
            if unroll && roll != 0.0 {
                // The step turns the way it goes on screen, through the roll the view has, and the
                // roll comes a step nearer upright at a steady rate.
                let (tx, ty) = through(roll, dx, dy);
                let left = (dx.hypot(dy) * std::f64::consts::PI / UNROLL_TRAVEL).min(roll.abs());
                match pivot {
                    Some(p) => cam.orbit_about(p, tx, ty),
                    None => cam.orbit(tx, ty),
                }
                cam.roll = roll - roll.signum() * left;
            } else {
                match pivot {
                    Some(p) => cam.orbit_about(p, dx, dy),
                    None => cam.orbit(dx, dy),
                }
            }
        }
    }
}

/// Roll `cam` about the line of sight through `about` (on screen at `centre`) as far as the
/// pointer went around it from `from` to `to`, like a dial; `about` keeps its place.
pub fn roll(cam: &mut Camera, about: Vec3, centre: [f64; 2], from: [f64; 2], to: [f64; 2]) {
    let by = dial_turn(centre, from, to);
    if by == 0.0 || !by.is_finite() {
        return;
    }
    let keep = about.is_finite().then(|| cam.frame_coords(about));
    cam.roll = wrapped(cam.roll + by);
    if let Some(coords) = keep {
        cam.place(about, coords);
    }
}

/// The angle (radians, in (−π, π]) the pointer went around `centre` from `from` to `to` on screen;
/// 0 when either end is inside [`ROLL_DEAD_ZONE`] or a point isn't finite.
fn dial_turn(centre: [f64; 2], from: [f64; 2], to: [f64; 2]) -> f64 {
    let [(fx, fy), (tx, ty)] = [from, to].map(|p| (p[0] - centre[0], p[1] - centre[1]));
    if ![fx, fy, tx, ty].iter().all(|v| v.is_finite()) || fx.hypot(fy) < ROLL_DEAD_ZONE || tx.hypot(ty) < ROLL_DEAD_ZONE {
        return 0.0;
    }
    wrapped(ty.atan2(tx) - fy.atan2(fx))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `b` is `a` to within rounding.
    fn same(a: Vec3, b: Vec3) -> bool {
        (a - b).len() < 1e-9
    }

    /// A turntable step is FieldCraft's own orbit: the same
    /// yaw and pitch, and the pivot stays where it was on screen.
    #[test]
    fn a_turntable_step_is_the_orbit_it_always_was() {
        let pivot = Vec3::new(0.3, -0.2, 0.1);
        let mut ours = Camera { target: Vec3::new(0.1, 0.0, 0.0), distance: 2.0, ..Camera::default() };
        let mut before = ours;
        before.orbit_about(pivot, 25.0, -10.0);
        let at = Camera::frame_coords(&ours, pivot);
        orbit(&mut ours, Style::Turntable { unroll: true }, Some(pivot), 25.0, -10.0);
        assert!((ours.yaw - before.yaw).abs() < 1e-12 && (ours.pitch - before.pitch).abs() < 1e-12, "{ours:?} {before:?}");
        let now = Camera::frame_coords(&ours, pivot);
        assert!(same(at, now), "{at:?} {now:?}");
    }

    /// A free orbit goes over the pole without stopping, and the pivot keeps its place.
    #[test]
    fn a_free_orbit_goes_over_the_top() {
        let pivot = Vec3::new(0.0, 0.0, 0.5);
        let mut cam = Camera { distance: 3.0, ..Camera::default() };
        let at = Camera::frame_coords(&cam, pivot);
        for _ in 0..39 {
            orbit(&mut cam, Style::Free { upright: false, through_roll: false }, Some(pivot), 0.0, 10.0);
        }
        assert!(cam.is_valid());
        // 39 steps of ten points turn 3.12 radians: over a pole, the view is upside down.
        assert!(cam.basis().1.z < 0.0, "upside down after going over the top: {cam:?}");
        let now = Camera::frame_coords(&cam, pivot);
        assert!(same(at, now));
        let mut turntable = Camera { distance: 3.0, ..Camera::default() };
        for _ in 0..60 {
            orbit(&mut turntable, Style::Turntable { unroll: true }, None, 0.0, 10.0);
        }
        assert!(turntable.basis().1.z >= 0.0, "a turntable orbit stops short of the pole");
    }

    /// A turntable orbit stands a rolled view upright as the pointer moves (on by default), or
    /// keeps the roll (off).
    #[test]
    fn a_turntable_orbit_stands_a_rolled_view_upright() {
        let rolled = Camera { roll: 0.6, ..Camera::default() };
        let mut cam = rolled;
        for _ in 0..40 {
            orbit(&mut cam, Style::Turntable { unroll: true }, None, 4.0, 0.0);
        }
        assert_eq!(cam.roll, 0.0, "upright after enough travel");
        let mut kept = rolled;
        orbit(&mut kept, Style::Turntable { unroll: false }, None, 40.0, 0.0);
        assert_eq!(kept.roll, 0.6);
    }

    /// A roll drag turns the picture as far as the pointer went around the centre, keeps the point
    /// it turns about where it was, and does nothing inside the dead zone.
    #[test]
    fn a_roll_drag_turns_like_a_dial() {
        let about = Vec3::new(0.2, 0.1, 0.0);
        let mut cam = Camera { distance: 2.0, ..Camera::default() };
        let at = Camera::frame_coords(&cam, about);
        roll(&mut cam, about, [100.0, 100.0], [200.0, 100.0], [100.0, 200.0]);
        assert!((cam.roll - std::f64::consts::FRAC_PI_2).abs() < 1e-9, "{}", cam.roll);
        let now = Camera::frame_coords(&cam, about);
        assert!(same(at, now));
        let before = cam;
        roll(&mut cam, about, [100.0, 100.0], [101.0, 100.0], [100.0, 101.0]);
        assert_eq!(cam, before);
    }

    /// An upright free orbit turns sideways as the turntable does, and goes on past the pole,
    /// where its yaw is kept and the view stays valid.
    #[test]
    fn an_upright_free_orbit_turns_sideways_like_the_turntable() {
        let mut free = Camera { pitch: 0.3, ..Camera::default() };
        let mut table = free;
        orbit(&mut free, Style::Free { upright: true, through_roll: false }, None, 30.0, 0.0);
        orbit(&mut table, Style::Turntable { unroll: false }, None, 30.0, 0.0);
        assert!((free.yaw - table.yaw).abs() < 1e-9 && (free.pitch - table.pitch).abs() < 1e-9, "{free:?} {table:?}");
        assert!(free.roll.abs() < 1e-9);
        for _ in 0..80 {
            orbit(&mut free, Style::Free { upright: true, through_roll: false }, None, 0.0, 10.0);
            assert!(free.is_valid(), "{free:?}");
        }
    }

    /// Hostile steps leave the camera alone.
    #[test]
    fn steps_that_are_not_numbers_do_nothing() {
        let mut cam = Camera::default();
        let before = cam;
        for style in [
            Style::Turntable { unroll: true },
            Style::Free { upright: true, through_roll: true },
            Style::Free { upright: true, through_roll: false },
            Style::Free { upright: false, through_roll: false },
        ] {
            orbit(&mut cam, style, Some(Vec3::new(f64::NAN, 0.0, 0.0)), f64::NAN, 1.0);
            orbit(&mut cam, style, None, f64::INFINITY, 0.0);
        }
        roll(&mut cam, Vec3::ZERO, [f64::NAN, 0.0], [1.0, 0.0], [0.0, 1.0]);
        assert_eq!(cam, before);
    }
}
