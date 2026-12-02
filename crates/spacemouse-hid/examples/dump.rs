//! Prints what the SpaceMouse sends: connection events, button edges and the newest motion sample.
//!
//! `cargo run -p fieldcraft-spacemouse-hid --example dump [seconds]` (default 5; 0 runs until
//! interrupted). Reads only; the vendor driver keeps working. Needs no input: with no device it
//! reports that and exits after the time is up.

#[cfg(not(target_arch = "wasm32"))]
use std::time::{Duration, Instant};

#[cfg(not(target_arch = "wasm32"))]
use fieldcraft_spacemouse_hid::{DeviceEvent, SpaceMouse};

#[cfg(target_arch = "wasm32")]
fn main() {}

#[cfg(not(target_arch = "wasm32"))]
fn main() -> std::process::ExitCode {
    use std::process::ExitCode;
    // The duration: absent means 5 s; anything given must be a whole number of seconds (an
    // argument that is not text, or not a number, is refused rather than ignored).
    let seconds: u64 = match std::env::args_os().nth(1) {
        None => 5,
        Some(arg) => match arg.to_str().and_then(|a| a.parse().ok()) {
            Some(s) => s,
            None => {
                eprintln!("usage: dump [seconds] (a whole number; 0 runs until stopped)");
                return ExitCode::FAILURE;
            }
        },
    };
    // 0 runs until stopped; a duration too long for the clock is refused rather than overflowing.
    let end = match seconds {
        0 => None,
        s => match Instant::now().checked_add(Duration::from_secs(s)) {
            Some(end) => Some(end),
            None => {
                eprintln!("{s} seconds is too long; give 0 to run until stopped");
                return ExitCode::FAILURE;
            }
        },
    };
    let sm = match SpaceMouse::start() {
        Ok(sm) => sm,
        Err(e) => {
            eprintln!("could not start the reader thread: {e}");
            return ExitCode::FAILURE;
        }
    };
    let (mut last_seq, mut connected, mut samples) = (0, false, 0u64);
    while end.is_none_or(|e| Instant::now() < e) {
        let polled = sm.poll();
        for event in polled.events {
            match event {
                DeviceEvent::Connected(d) => {
                    connected = true;
                    println!("connected: {} ({:04x}:{:04x}, {} layout)", d.name, d.vendor_id, d.product_id, d.layout.label());
                }
                DeviceEvent::Disconnected => println!("disconnected"),
                DeviceEvent::Buttons { state, changed, .. } => println!("buttons: state {state:#010x} changed {changed:#010x}"),
            }
        }
        if let Some(m) = polled.motion.filter(|m| m.sequence != last_seq) {
            last_seq = m.sequence;
            samples += 1;
            println!("motion #{}: {:?} buttons {:#x}", m.sequence, m.axes, m.buttons);
        }
        std::thread::sleep(Duration::from_millis(8));
    }
    println!("done: device {}, {samples} motion samples seen", if connected { "found" } else { "not found" });
    ExitCode::SUCCESS
}
