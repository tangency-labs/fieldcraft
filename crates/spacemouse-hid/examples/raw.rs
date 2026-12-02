//! Prints the raw input reports of the first HID multi-axis controller: report id, length and
//! bytes, as the device sends them. The measurement the fixed report format (`report.rs`) is
//! checked against, on a platform that gives no report descriptor.
//!
//! `cargo run -p fieldcraft-spacemouse-hid --example raw [count]` (default 40 reports). Opens the
//! device read-only, like the reader; the vendor driver keeps working. Push, turn and tilt the cap
//! and press each button while it runs.

#[cfg(target_arch = "wasm32")]
fn main() {}

#[cfg(not(target_arch = "wasm32"))]
fn main() -> std::process::ExitCode {
    use std::process::ExitCode;

    use async_hid::{AsyncHidRead, HidBackend};
    use fieldcraft_spacemouse_hid::ids::is_multi_axis_controller;
    use futures_lite::StreamExt;
    use futures_lite::future::block_on;

    let count: usize = match std::env::args_os().nth(1) {
        None => 40,
        Some(arg) => match arg.to_str().and_then(|a| a.parse().ok()).filter(|n| (1..=10_000).contains(n)) {
            Some(n) => n,
            None => {
                eprintln!("usage: raw [count] (1 to 10000 reports)");
                return ExitCode::FAILURE;
            }
        },
    };
    block_on(async {
        let backend = HidBackend::default();
        let mut devices = match backend.enumerate().await {
            Ok(d) => d,
            Err(e) => {
                eprintln!("HID enumeration failed: {e}");
                return ExitCode::FAILURE;
            }
        };
        while let Some(device) = devices.next().await {
            if !is_multi_axis_controller(device.usage_page, device.usage_id) {
                continue;
            }
            println!(
                "{:04x}:{:04x} {:?} (usage {:#04x}/{:#04x})",
                device.vendor_id, device.product_id, device.name, device.usage_page, device.usage_id
            );
            let mut reader = match device.open_readable().await {
                Ok(r) => r,
                Err(e) => {
                    eprintln!("could not open it: {e}");
                    continue;
                }
            };
            let mut buf = [0_u8; 64];
            for _ in 0..count {
                match reader.read_input_report(&mut buf).await {
                    Ok(n) => {
                        let bytes = buf.get(..n).unwrap_or(&[]);
                        let hex: Vec<String> = bytes.iter().map(|b| format!("{b:02x}")).collect();
                        println!("id {:#04x} len {n:2}: {}", bytes.first().copied().unwrap_or(0), hex.join(" "));
                    }
                    Err(e) => {
                        eprintln!("read failed: {e}");
                        return ExitCode::FAILURE;
                    }
                }
            }
            return ExitCode::SUCCESS;
        }
        eprintln!("no HID multi-axis controller found");
        ExitCode::FAILURE
    })
}
