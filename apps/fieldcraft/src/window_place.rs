//! The main window's size and place between runs (#2383): `window.json` in the app's data folder,
//! written at exit and read at the next start. The size is in the system's points, so it does not
//! depend on the interface's scale; the place is in the units the system lays its monitors out in.
//! A run driven by automation neither reads nor writes it.

use std::path::PathBuf;
use std::sync::{Arc, Weak};
use std::time::{Duration, Instant};

use egui::{Pos2, Rect, Vec2, pos2, vec2};
use serde_json::{Value, json};
use winit::dpi::{LogicalPosition, LogicalSize, PhysicalPosition};
use winit::window::Window;

/// Largest file read: it holds one window.
const MAX_BYTES: u64 = 4096;
/// Largest size or coordinate read, far beyond any desktop.
const MAX_COORDINATE: f64 = 100_000.0;
/// What of a window's top edge must be on a monitor for the user to reach and drag it, in points.
const REACHABLE: Vec2 = vec2(120.0, 30.0);
/// How long a window stands still before its size and place are kept.
const SETTLED: Duration = Duration::from_millis(500);

/// A window as the last run left it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kept {
    /// The top-left corner when neither maximized nor fullscreen: physical pixels, points on macOS.
    /// `None` where the system doesn't say (Wayland).
    at: Option<Pos2>,
    /// The size inside the frame when neither maximized nor fullscreen, in points.
    size: Vec2,
    /// How many units of `at` made a point where it was.
    unit: f32,
    maximized: bool,
    fullscreen: bool,
}

/// A monitor's area in the units of [`Kept::at`], and how many of them make a point.
#[derive(Clone, Copy, Debug)]
struct Monitor {
    area: Rect,
    unit: f32,
}

impl Kept {
    fn to_json(self) -> Value {
        json!({
            "at": self.at.map(|p| [p.x, p.y]),
            "size": [self.size.x, self.size.y],
            "unit": self.unit,
            "maximized": self.maximized,
            "fullscreen": self.fullscreen,
        })
    }

    /// `None` for anything but a window of at least `least` points.
    fn from_json(v: &Value, least: Vec2) -> Option<Kept> {
        let pair = |key: &str| {
            let number = |i| v.get(key)?.get(i)?.as_f64().filter(|n| n.abs() <= MAX_COORDINATE).map(|n| n as f32);
            Some((number(0)?, number(1)?))
        };
        let flag = |key: &str| v.get(key).and_then(Value::as_bool).unwrap_or(false);
        let (w, h) = pair("size")?;
        let unit = v.get("unit").and_then(Value::as_f64).filter(|u| (0.1..=100.0).contains(u)).unwrap_or(1.0) as f32;
        Some(Kept {
            at: pair("at").map(|(x, y)| pos2(x, y)),
            size: vec2(w, h).max(least),
            unit,
            maximized: flag("maximized"),
            fullscreen: flag("fullscreen"),
        })
    }

    /// Where the window opens on the `monitors` there are now, the primary one first: its place, if the
    /// user can reach the window there, else moved (and shrunk, if need be) into the monitor it is most
    /// on, or centred on the primary one when it is on none. `None` without a place or a monitor.
    fn place(&self, monitors: &[Monitor]) -> Option<(Pos2, Vec2)> {
        let at = self.at?;
        // As it was left, for every monitor the same, whatever their scales.
        let window = Rect::from_min_size(at, self.size * self.unit);
        let overlap = |m: &Monitor| m.covered(window).map_or(0.0, |r| r.area());
        let Some(m) = monitors.iter().filter(|m| overlap(m) > 0.0).max_by(|a, b| overlap(a).total_cmp(&overlap(b))) else {
            let primary = monitors.first()?;
            let size = self.size.min(primary.room());
            return Some((primary.centred(size), size));
        };
        let whole = m.area.size() / m.unit;
        let fits = self.size.x <= whole.x && self.size.y <= whole.y;
        // As it opens: at the scale of the monitor it is on now.
        let window = Rect::from_min_size(at, self.size * m.unit);
        let reachable = monitors.iter().any(|m| {
            let m = Monitor { area: m.usable(), ..*m };
            at.y >= m.area.min.y && m.covered(window).is_some_and(|r| r.width() >= REACHABLE.x * m.unit && r.height() >= REACHABLE.y * m.unit)
        });
        if fits && reachable {
            return Some((at, self.size));
        }
        let size = if fits { self.size } else { self.size.min(m.room()) };
        let last = (m.usable().max - size * m.unit).max(m.area.min);
        Some((at.clamp(m.area.min, last), size))
    }

    /// Maximized or fullscreen on `monitor`: the size and place to go back to are on it too.
    fn follow_to(&mut self, monitor: &Monitor) {
        if self.at.is_some_and(|at| !monitor.area.contains(Rect::from_min_size(at, self.size * self.unit).center())) {
            self.at = Some(monitor.centred(self.size.min(monitor.room())));
            self.unit = monitor.unit;
        }
    }
}

impl Monitor {
    fn of(m: &winit::monitor::MonitorHandle) -> Monitor {
        let (at, size, scale) = (m.position(), m.size(), m.scale_factor() as f32);
        let area = Rect::from_min_size(pos2(at.x as f32, at.y as f32), vec2(size.width as f32, size.height as f32));
        if cfg!(target_os = "macos") { Monitor { area: area / scale, unit: 1.0 } } else { Monitor { area, unit: scale } }
    }

    /// The largest window put on it, in points. winit gives no work area, so room is left for a task
    /// bar, as for the first window.
    fn room(&self) -> Vec2 {
        (self.area.size() / self.unit - Vec2::splat(crate::WORK_AREA_RESERVE)).max(Vec2::splat(1.0))
    }

    /// Its area without the foot, where a task bar or the Dock may be.
    fn usable(&self) -> Rect {
        let foot = (crate::WORK_AREA_RESERVE * self.unit).min(self.area.height());
        Rect::from_min_max(self.area.min, self.area.max - vec2(0.0, foot))
    }

    fn centred(&self, size: Vec2) -> Pos2 {
        (self.area.min + (self.area.size() - size * self.unit) * 0.5).max(self.area.min)
    }

    /// The part of `window` that is on it.
    fn covered(&self, window: Rect) -> Option<Rect> {
        Some(window.intersect(self.area)).filter(|r| r.is_positive())
    }

    /// The window to go back to when it was never seen at its normal size: the default one, centred.
    /// Without its place where the system doesn't say it (`placed` false).
    fn first(&self, placed: bool) -> Kept {
        let size = crate::WINDOW_SIZE.min(self.room()).max(crate::MIN_WINDOW_SIZE);
        Kept { at: placed.then(|| self.centred(size)), size, unit: self.unit, maximized: false, fullscreen: false }
    }
}

type Seen = (Option<(i32, i32)>, (u32, u32));

/// The window kept between runs, and its file.
#[derive(Debug, Default)]
pub struct WindowPlace {
    /// `None` when nothing is kept: automation, or no data folder.
    file: Option<PathBuf>,
    /// As the last run left it, then as it was last seen in this one.
    kept: Option<Kept>,
    /// An earlier run's window is opened.
    restored: bool,
    /// The window, its place and size (in pixels) when last looked at, and when those changed.
    window: Weak<Window>,
    seen: Option<Seen>,
    moved: Option<Instant>,
}

impl WindowPlace {
    /// The window kept in `file`, of at least `least` points (a missing or damaged file gives none).
    pub fn load(file: Option<PathBuf>, least: Vec2) -> WindowPlace {
        let kept = file
            .as_ref()
            .filter(|f| std::fs::metadata(f).is_ok_and(|m| m.is_file() && m.len() <= MAX_BYTES))
            .and_then(|f| std::fs::read(f).ok())
            .and_then(|b| serde_json::from_slice(&b).ok())
            .and_then(|v| Kept::from_json(&v, least));
        WindowPlace { file, kept, restored: kept.is_some(), ..Default::default() }
    }

    /// The size to open at, in points, when an earlier run left one.
    pub fn size(&self) -> Option<Vec2> {
        self.kept.filter(|_| self.restored).map(|k| k.size)
    }

    /// Put `window` where the last run left it, before it is first shown. False when there is none.
    pub fn restore(&self, ctx: &egui::Context, window: &Window) -> bool {
        let Some(kept) = self.kept.filter(|_| self.restored) else { return false };
        let primary = window.primary_monitor();
        let others = window.available_monitors().filter(|m| Some(m) != primary.as_ref());
        let monitors: Vec<Monitor> = primary.iter().cloned().chain(others).map(|m| Monitor::of(&m)).collect();
        if let Some((at, size)) = kept.place(&monitors) {
            if cfg!(target_os = "macos") {
                window.set_outer_position(LogicalPosition::new(at.x, at.y));
            } else {
                window.set_outer_position(PhysicalPosition::new(at.x, at.y));
            }
            // After the move: the system may have resized it for another monitor's scale.
            let _ = window.request_inner_size(LogicalSize::new(size.x, size.y));
        }
        if kept.maximized {
            // eframe's command, which waits until the window is shown: X11 ignores it before.
            ctx.send_viewport_cmd(egui::ViewportCommand::Maximized(true));
        }
        true
    }

    /// Fullscreen again, once the window is shown: macOS ignores it before.
    pub fn restore_fullscreen(&self, ctx: &egui::Context) {
        if self.restored && self.kept.is_some_and(|k| k.fullscreen) {
            ctx.send_viewport_cmd(egui::ViewportCommand::Fullscreen(true));
        }
    }

    /// Follow the window: keep its size and place once they are unchanged for [`SETTLED`]. Until then they
    /// may be a step of the system's own animation.
    pub fn follow(&mut self, ctx: &egui::Context, window: &Arc<Window>) {
        if self.file.is_none() {
            return;
        }
        let size = window.inner_size();
        let seen = (window.outer_position().ok().map(|p| (p.x, p.y)), (size.width, size.height));
        if self.seen != Some(seen) {
            self.seen = Some(seen);
            self.moved = Some(Instant::now());
            self.window = Arc::downgrade(window);
        }
        let Some(moved) = self.moved else { return };
        match SETTLED.checked_sub(moved.elapsed()) {
            Some(left) if !left.is_zero() => ctx.request_repaint_after(left),
            _ => {
                self.moved = None;
                self.keep(window);
            }
        }
    }

    /// Keep the window's size and place. Maximized, fullscreen and minimized windows keep the ones they
    /// go back to, or the default ones before the first of those (a small monitor's first window opens
    /// maximized). Not in every frame: reading
    /// these states there can hang a macOS window without a frame (emilk/egui#3494). Ours has one.
    fn keep(&mut self, window: &Window) {
        if window.is_minimized() == Some(true) {
            return;
        }
        let (fullscreen, maximized) = (window.fullscreen().is_some(), window.is_maximized());
        if fullscreen || maximized {
            let monitor = window.current_monitor().map(|m| Monitor::of(&m));
            if self.kept.is_none() {
                self.kept = monitor.map(|m| m.first(window.outer_position().is_ok()));
            }
            if let Some(kept) = &mut self.kept {
                kept.fullscreen = fullscreen;
                // A fullscreen window on macOS also counts as maximized.
                kept.maximized = maximized && !fullscreen;
                if let Some(monitor) = monitor {
                    kept.follow_to(&monitor);
                }
            }
            return;
        }
        let scale = window.scale_factor() as f32;
        let size = window.inner_size();
        if size.width == 0 || size.height == 0 {
            return;
        }
        let (pixels, unit) = if cfg!(target_os = "macos") { (scale, 1.0) } else { (1.0, scale) };
        self.kept = Some(Kept {
            at: window.outer_position().ok().map(|p| pos2(p.x as f32, p.y as f32) / pixels),
            size: vec2(size.width as f32, size.height as f32) / scale,
            unit,
            maximized: false,
            fullscreen: false,
        });
    }

    /// Write the window at exit, as it is now, through a file beside it, so that an interrupted write leaves the old one.
    pub fn save(&mut self) {
        if let Some(window) = self.window.upgrade() {
            self.keep(&window);
        }
        let (Some(file), Some(kept)) = (&self.file, self.kept) else { return };
        let written = || {
            if let Some(dir) = file.parent() {
                std::fs::create_dir_all(dir)?;
            }
            let new = file.with_extension("json.new");
            std::fs::write(&new, kept.to_json().to_string())?;
            std::fs::rename(&new, file)
        };
        if let Err(e) = written() {
            log::warn!("window place: {}: {e}", file.display());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LEAST: Vec2 = vec2(960.0, 600.0);

    fn monitor(x: f32, y: f32, w: f32, h: f32, unit: f32) -> Monitor {
        Monitor { area: Rect::from_min_size(pos2(x, y), vec2(w, h)), unit }
    }

    fn kept(x: f32, y: f32, w: f32, h: f32) -> Kept {
        Kept { at: Some(pos2(x, y)), size: vec2(w, h), unit: 1.0, maximized: false, fullscreen: false }
    }

    #[test]
    fn a_window_opens_where_it_was_or_back_in_view() {
        let one = [monitor(0.0, 0.0, 1920.0, 1080.0, 1.0)];
        let two = [one[0], monitor(1920.0, 0.0, 2560.0, 1440.0, 1.0)];
        let place = |k: Kept, m: &[Monitor]| k.place(m).map(|(p, s)| (p.x, p.y, s.x, s.y));
        assert_eq!(place(kept(100.0, 50.0, 1200.0, 800.0), &one), Some((100.0, 50.0, 1200.0, 800.0)));
        assert_eq!(place(kept(1500.0, 50.0, 1200.0, 800.0), &one), Some((1500.0, 50.0, 1200.0, 800.0)), "partly off the side, as left");
        assert_eq!(place(kept(1500.0, 50.0, 1200.0, 800.0), &two), Some((1500.0, 50.0, 1200.0, 800.0)), "across two monitors");
        // On the second monitor, which is then unplugged.
        assert_eq!(place(kept(2400.0, 200.0, 1200.0, 800.0), &two), Some((2400.0, 200.0, 1200.0, 800.0)));
        assert_eq!(place(kept(2400.0, 200.0, 1200.0, 800.0), &one), Some((360.0, 140.0, 1200.0, 800.0)), "centred");
        assert_eq!(place(kept(2400.0, 200.0, 2400.0, 1300.0), &one), Some((40.0, 40.0, 1840.0, 1000.0)), "centred, with room for the task bar");
        assert_eq!(place(kept(0.0, 0.0, 1200.0, 800.0), &[]), None);
        // Its title out of reach: above the screen, or a sliver at its side or foot.
        assert_eq!(place(kept(100.0, -300.0, 1200.0, 800.0), &one), Some((100.0, 0.0, 1200.0, 800.0)));
        assert_eq!(place(kept(1900.0, 50.0, 1200.0, 800.0), &one), Some((720.0, 50.0, 1200.0, 800.0)));
        assert_eq!(place(kept(100.0, 1070.0, 1200.0, 800.0), &one), Some((100.0, 200.0, 1200.0, 800.0)));
        assert_eq!(place(kept(100.0, 1040.0, 1200.0, 800.0), &one), Some((100.0, 200.0, 1200.0, 800.0)), "behind the task bar");
        assert_eq!(place(kept(0.0, 0.0, 1920.0, 1040.0), &one), Some((0.0, 0.0, 1920.0, 1040.0)), "all of the work area, as left");
        // Larger than the monitor it is on, which stays the one it opens on.
        assert_eq!(place(kept(1900.0, 50.0, 2800.0, 1500.0), &two), Some((1920.0, 0.0, 2480.0, 1360.0)));
        // At 150 % a monitor of 1920 × 1080 pixels has room for 1280 × 720 points.
        assert_eq!(
            place(Kept { unit: 1.5, ..kept(300.0, 200.0, 1400.0, 900.0) }, &[monitor(0.0, 0.0, 1920.0, 1080.0, 1.5)]),
            Some((120.0, 0.0, 1200.0, 640.0))
        );
        assert_eq!(Kept { at: None, ..kept(0.0, 0.0, 1200.0, 800.0) }.place(&one), None, "no place on Wayland");
    }

    /// A window mostly on a monitor of scale 1, beside one of scale 2 (physical pixels).
    #[test]
    fn monitors_of_other_scales_measure_the_same_window() {
        let (a, b) = (monitor(0.0, 0.0, 1920.0, 1080.0, 1.0), monitor(1920.0, 0.0, 2560.0, 1440.0, 2.0));
        let on_a = kept(1000.0, 100.0, 1200.0, 800.0);
        assert_eq!(on_a.place(&[a, b]), Some((pos2(1000.0, 100.0), on_a.size)), "as left");
        // Its title above the screen: back in view on the monitor it was most on.
        let high = kept(1000.0, -300.0, 1200.0, 800.0);
        assert_eq!(high.place(&[a, b]), Some((pos2(720.0, 0.0), high.size)));
        // Left at scale 2 on a monitor that is gone: at scale 1 it would end before A begins.
        let gone = Kept { unit: 2.0, ..kept(-1100.0, 100.0, 1000.0, 620.0) };
        assert_eq!(gone.place(&[a]), Some((pos2(0.0, 100.0), gone.size)));
        // At the left edge of B with its own scale, it is B's.
        let on_b = Kept { unit: 2.0, ..kept(1900.0, 100.0, 1000.0, 620.0) };
        assert_eq!(on_b.place(&[a, b]), Some((pos2(1900.0, 100.0), on_b.size)));
    }

    /// The first window of a small monitor opens maximized, and is kept so.
    #[test]
    fn a_first_window_that_opens_maximized_is_kept() {
        let small = monitor(0.0, 0.0, 1920.0, 1080.0, 1.25);
        let first = small.first(true);
        assert_eq!((first.size, first.unit), (vec2(1400.0, 784.0), 1.25));
        let (at, size) = first.place(&[small]).unwrap();
        assert!(small.area.contains_rect(Rect::from_min_size(at, size * 1.25)), "{at:?} {size:?}");
        assert_eq!(small.first(false).at, None, "no place on Wayland");
    }

    #[test]
    fn a_maximized_window_goes_back_to_normal_on_the_monitor_it_is_on() {
        let (left, right) = (monitor(0.0, 0.0, 1920.0, 1080.0, 1.0), monitor(1920.0, 0.0, 2560.0, 1440.0, 1.0));
        let mut k = Kept { maximized: true, ..kept(100.0, 50.0, 1200.0, 800.0) };
        k.follow_to(&left);
        assert_eq!(k.at, Some(pos2(100.0, 50.0)), "it did not move");
        k.follow_to(&right);
        assert_eq!((k.at, k.size), (Some(pos2(2600.0, 320.0)), vec2(1200.0, 800.0)));
        let mut wayland = Kept { at: None, ..k };
        wayland.follow_to(&left);
        assert_eq!(wayland.at, None);
    }

    #[test]
    fn the_window_is_kept_between_runs() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-window-{}", std::process::id()));
        let file = dir.join("data").join("window.json");
        let mut first = WindowPlace::load(Some(file.clone()), LEAST);
        assert_eq!(first.size(), None, "a first run opens centred");
        first.save();
        assert!(!file.exists(), "nothing seen, nothing kept");
        for left in [
            Kept { unit: 1.25, ..kept(-80.5, 60.0, 1200.0, 800.0) },
            Kept { maximized: true, ..kept(0.0, 0.0, 1400.0, 900.0) },
            Kept { at: None, fullscreen: true, ..kept(0.0, 0.0, 1400.0, 900.0) },
        ] {
            WindowPlace { file: Some(file.clone()), kept: Some(left), ..Default::default() }.save();
            let next = WindowPlace::load(Some(file.clone()), LEAST);
            assert_eq!((next.kept, next.size()), (Some(left), Some(left.size)));
        }
        let size = |text: &str| {
            std::fs::write(&file, text).unwrap();
            WindowPlace::load(Some(file.clone()), LEAST).size()
        };
        assert_eq!(size(r#"{"size": [10, -5]}"#), Some(LEAST), "never smaller than the window may be");
        for damaged in ["", "{", "[]", r#"{"at": [0, 0]}"#, r#"{"size": [1e9, 800]}"#, r#"{"size": [1200]}"#, r#"{"size": "large"}"#] {
            assert_eq!(size(damaged), None, "{damaged:?} opens centred");
        }
        assert_eq!(size(&format!("{}{}", r#"{"size": [1200, 800]}"#, " ".repeat(5000))), None, "too large for one window");
        std::fs::remove_dir_all(&dir).unwrap();

        // Automation: no file.
        let mut none = WindowPlace { kept: Some(kept(0.0, 0.0, 1200.0, 800.0)), ..WindowPlace::load(None, LEAST) };
        assert_eq!(none.size(), None);
        none.save();
    }
}
